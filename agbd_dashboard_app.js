/******************************************************************************
 * AGBD Decadal Dynamics Dashboard (2014–2025) + 2018 / 2023 validation
 * Google Earth Engine Code Editor app script.
 *
 * Assets (built by prepare_gee_assets.py, uploaded via Assets > NEW > GeoTIFF):
 *   PRED_ASSET : 12-band Int16 predicted AGBD (Mg/ha), bands 2014..2025, nodata -1
 *   REF_ASSET  : 2-band Float32 reference AGBD (Mg/ha, already x10), bands 2018, 2023,
 *                nodata -9999 — from agb_density_{2018,2023}_30m_common_valid_x10.tif
 * Both are on the same 30 m EPSG:26917 grid; all statistics use that native grid.
 ******************************************************************************/

// =============================== CONFIG =====================================
var PRED_ASSET = 'projects/YOUR_CLOUD_PROJECT/assets/agbd_pred_2014_2025';
var REF_ASSET  = 'projects/YOUR_CLOUD_PROJECT/assets/agbd_ref_2018_2023_x10';
var REGIONS_ASSET = '';          // optional FeatureCollection, e.g. the MPE polygons
var REGION_NAME_FIELD = 'NAME';  // property used to label REGIONS_ASSET features
var CHANGE_T_DEFAULT = 10;       // Mg/ha threshold for loss / stable / gain
var START = 2014, END = 2025, REF_YEARS = [2018, 2023];
var MIN_YEARS = 3;               // minimum selected years for a trend
var PIXEL_HA = 0.09;             // 30 m x 30 m
var SIG = 0.05;                  // trend significance level
var N_SCATTER = 2000;            // sampled pixels per scatter plot
var LOESS_SPAN = 0.6;            // fraction of selected years used by each LOESS fit

// ================================ DATA ======================================
var ALL_YEARS = [];
for (var yy = START; yy <= END; yy++) ALL_YEARS.push(yy);
function b(y) { return 'b' + y; }
var PRED_BANDS = ALL_YEARS.map(b);
var REF_BANDS = REF_YEARS.map(function (y) { return 'r' + y; });

var predRaw = ee.Image(PRED_ASSET).rename(PRED_BANDS);
predRaw = predRaw.updateMask(predRaw.gte(0));
var refRaw = ee.Image(REF_ASSET).rename(REF_BANDS);
refRaw = refRaw.updateMask(refRaw.gt(-9998).and(refRaw.eq(refRaw)));  // also drops NaN

var PROJ = predRaw.select(0).projection();
var STUDY_AREA = predRaw.select(0).geometry();

// Common mask: valid reference in both years AND prediction valid in every year.
var COMMON = predRaw.mask().reduce(ee.Reducer.min())
  .and(refRaw.mask().reduce(ee.Reducer.min())).selfMask();
var pred = predRaw.updateMask(COMMON);
var ref = refRaw.updateMask(COMMON);

// Per-pixel decadal metrics for a set of selected years ----------------------
function buildTrend(years) {
  var bands = years.map(b);
  var sub = pred.select(bands);
  var ic = ee.ImageCollection.fromImages(years.map(function (y) {
    return ee.Image.constant(y - years[0]).toFloat().rename('t')
      .addBands(pred.select([b(y)], ['agbd']).toFloat());
  }));
  var slope = ic.reduce(ee.Reducer.sensSlope()).select('slope').updateMask(COMMON);
  var pear = ic.reduce(ee.Reducer.pearsonsCorrelation()).updateMask(COMMON); // correlation, p-value
  var sig = pear.select('p-value').lt(SIG);
  var cls = ee.Image(0)
    .where(sig.and(slope.lt(0)), -1)
    .where(sig.and(slope.gt(0)), 1)
    .toInt8().rename('trend_class').updateMask(COMMON);
  var e = Math.max(1, Math.min(3, Math.floor(years.length / 2)));
  var first = pred.select(bands.slice(0, e)).reduce(ee.Reducer.mean()).rename('first');
  var last = pred.select(bands.slice(-e)).reduce(ee.Reducer.mean()).rename('last');
  return {
    years: years, e: e, slope: slope, pear: pear, cls: cls, first: first, last: last,
    epoch: last.subtract(first).rename('epoch_change'),
    net: pred.select(b(years[years.length - 1])).subtract(pred.select(b(years[0]))).rename('net_change'),
    cv: sub.reduce(ee.Reducer.stdDev()).divide(sub.reduce(ee.Reducer.mean()).max(1))
      .multiply(100).rename('cv')
  };
}

var regionsFC = REGIONS_ASSET ? ee.FeatureCollection(REGIONS_ASSET) : null;

// =============================== STATE ======================================
var state = {
  year: 2018,                 // year shown on the map
  compareYear: START,         // for the "change between two years" layer
  selYears: ALL_YEARS.slice(),
  smooth: 'loess',            // none | ma3 | ma5 | loess
  showSen: true,
  layer: null,
  changeT: CHANGE_T_DEFAULT,
  region: STUDY_AREA,
  regionName: 'Whole study area',
  tab: 'dynamics',
  point: null,
  pointLL: null,
  drawing: false,
  token: 0,
  cache: {}
};
state.T = buildTrend(state.selYears);

function rr(img, reducer, region) {
  return img.reduceRegion({
    reducer: reducer, geometry: region, crs: PROJ, maxPixels: 1e10, tileScale: 4
  });
}
function nearestRef(y) { return y <= 2020 ? 2018 : 2023; }
function yearSpan() { var s = state.selYears; return s[0] + '–' + s[s.length - 1]; }

// ======================= CLIENT-SIDE SMOOTHING / TREND ======================
// Centred moving average over w neighbouring *selected* years (w = 3 or 5); shrinks at the ends.
function movingAvg(xs, ys, w) {
  var k = (w - 1) / 2;
  return xs.map(function (x0, i) {
    var s = 0, n = 0;
    for (var j = Math.max(0, i - k); j <= Math.min(xs.length - 1, i + k); j++) {
      if (ys[j] !== null) { s += ys[j]; n++; }
    }
    return n ? s / n : null;
  });
}
// LOESS: local linear regression with tricube weights on the nearest span*n points.
function loess(xs, ys, span) {
  var n = xs.length, q = Math.min(n, Math.max(3, Math.ceil(span * n)));
  return xs.map(function (x0) {
    var d = xs.map(function (x) { return Math.abs(x - x0); });
    var h = d.slice().sort(function (a, c) { return a - c; })[q - 1] * 1.0001 + 1e-9;
    var sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
    xs.forEach(function (x, j) {
      var u = d[j] / h, w = u < 1 ? Math.pow(1 - u * u * u, 3) : 0;
      sw += w; sx += w * x; sy += w * ys[j]; sxx += w * x * x; sxy += w * x * ys[j];
    });
    var den = sw * sxx - sx * sx;
    if (Math.abs(den) < 1e-9) return sy / sw;
    var b1 = (sw * sxy - sx * sy) / den;
    return (sy - b1 * sx) / sw + b1 * x0;
  });
}
function smoothSeries(xs, ys) {
  if (state.smooth === 'ma3') return movingAvg(xs, ys, 3);
  if (state.smooth === 'ma5') return movingAvg(xs, ys, 5);
  if (state.smooth === 'loess') return loess(xs, ys, LOESS_SPAN);
  return null;
}
var SMOOTH_LABEL = {none: 'None', ma3: '3-yr moving average', ma5: '5-yr moving average',
                    loess: 'LOESS (span ' + LOESS_SPAN + ')'};

function median(a) {
  var s = a.slice().sort(function (x, y) { return x - y; }), m = Math.floor(s.length / 2);
  return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
}
function erf(x) {  // Abramowitz & Stegun 7.1.26
  var t = 1 / (1 + 0.3275911 * Math.abs(x));
  var y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t +
          0.254829592) * t * Math.exp(-x * x);
  return x >= 0 ? y : -y;
}
// Sen's slope + Mann–Kendall test (no tie correction) for a short series.
function senMK(xs, ys) {
  var slopes = [], S = 0, n = xs.length;
  for (var i = 0; i < n; i++) for (var j = i + 1; j < n; j++) {
    slopes.push((ys[j] - ys[i]) / (xs[j] - xs[i]));
    S += ys[j] > ys[i] ? 1 : (ys[j] < ys[i] ? -1 : 0);
  }
  var slope = median(slopes);
  var icpt = median(xs.map(function (x, k) { return ys[k] - slope * x; }));
  var varS = n * (n - 1) * (2 * n + 5) / 18;
  var z = S > 0 ? (S - 1) / Math.sqrt(varS) : (S < 0 ? (S + 1) / Math.sqrt(varS) : 0);
  var p = 2 * (1 - 0.5 * (1 + erf(Math.abs(z) / Math.SQRT2)));
  return {slope: slope, intercept: icpt, S: S, z: z, p: p,
          line: xs.map(function (x) { return icpt + slope * x; })};
}

// ============================== STYLES ======================================
var C = {
  ink: '#202124', muted: '#5f6368', line: '#dadce0', accent: '#1a73e8',
  green: '#238b45', dark: '#00441b', light: '#a1d99b', red: '#d7301f', ref: '#d7301f',
  smooth: '#e6550d', sen: '#3182bd'
};
var S = {
  h1: {fontSize: '20px', fontWeight: 'bold', color: C.ink, margin: '4px 8px 0 8px'},
  sub: {fontSize: '12px', color: C.muted, margin: '2px 8px 8px 8px'},
  h2: {fontSize: '14px', fontWeight: 'bold', color: C.ink, margin: '14px 8px 4px 8px'},
  label: {fontSize: '12px', color: C.muted, margin: '6px 8px 2px 8px'},
  muted: {fontSize: '12px', color: C.muted, margin: '4px 8px'},
  note: {fontSize: '11px', color: C.muted, margin: '2px 8px 8px 8px', whiteSpace: 'pre-wrap'},
  warn: {fontSize: '12px', color: C.red, margin: '2px 8px'}
};

var DIVERGING = ['#8c510a', '#d8b365', '#f6e8c3', '#f5f5f5', '#c7eae5', '#5ab4ac', '#01665e'];
var VIS = {
  agbd: {min: 0, max: 150, palette: ['#ffffe5', '#d9f0a3', '#78c679', '#238443', '#004529']},
  diff: {min: -60, max: 60, palette: DIVERGING},
  slope: {min: -5, max: 5, palette: DIVERGING},
  cls: {min: -1, max: 1, palette: ['#d7301f', '#e0e0e0', '#1a9850']},
  cv: {min: 0, max: 100, palette: ['#fff7ec', '#fdbb84', '#d7301f', '#7f0000']}
};

function fmt(v, d) {
  return (v === null || v === undefined || isNaN(v) || !isFinite(v)) ? '–' : Number(v).toFixed(d);
}
function pct(v, d) { return fmt(v, d === undefined ? 1 : d) + '%'; }
function signed(v, d) { return (v > 0 ? '+' : '') + fmt(v, d); }

// DataTable literal with explicit column types (handles nulls cleanly).
function table(cols, rows) {
  return {
    cols: cols.map(function (c) { return {label: c[0], type: c[1]}; }),
    rows: rows.map(function (r) {
      return {c: r.map(function (v) { return {v: v}; })};
    })
  };
}

// ============================ MAP LAYERS ====================================
function smoothedImage(y) {
  var k = state.smooth === 'ma5' ? 2 : 1, bands = [];
  for (var j = y - k; j <= y + k; j++) if (state.selYears.indexOf(j) >= 0) bands.push(b(j));
  if (!bands.length) bands = [b(y)];
  return {img: pred.select(bands).reduce(ee.Reducer.mean()), w: 2 * k + 1};
}

var LAYERS = {
  'AGBD – predicted (map year)': function () {
    return {img: pred.select(b(state.year)), vis: VIS.agbd, unit: 'Mg/ha',
            title: 'Predicted AGBD ' + state.year};
  },
  'AGBD – smoothed (centred mean, map year)': function () {
    var s = smoothedImage(state.year);
    return {img: s.img, vis: VIS.agbd, unit: 'Mg/ha',
            title: 'AGBD ' + state.year + ', ' + s.w + '-yr centred mean'};
  },
  'AGBD – reference (2018 / 2023)': function () {
    var y = nearestRef(state.year);
    return {img: ref.select('r' + y), vis: VIS.agbd, unit: 'Mg/ha', title: 'Reference AGBD ' + y};
  },
  'Difference: predicted − reference': function () {
    var y = nearestRef(state.year);
    return {img: pred.select(b(y)).subtract(ref.select('r' + y)), vis: VIS.diff,
            unit: 'Mg/ha', title: 'Predicted − reference ' + y};
  },
  'Change: map year − comparison year': function () {
    return {img: pred.select(b(state.year)).subtract(pred.select(b(state.compareYear))),
            vis: VIS.diff, unit: 'Mg/ha', title: 'AGBD ' + state.year + ' − ' + state.compareYear};
  },
  'Epoch change (selected years)': function () {
    var T = state.T;
    return {img: T.epoch, vis: VIS.diff, unit: 'Mg/ha',
            title: 'Mean of last ' + T.e + ' − first ' + T.e + ' selected yrs'};
  },
  "Sen's slope (selected years)": function () {
    return {img: state.T.slope, vis: VIS.slope, unit: 'Mg/ha/yr', title: "Sen's slope " + yearSpan()};
  },
  'Significant trend (selected years)': function () {
    return {img: state.T.cls, vis: VIS.cls, title: 'Trend class ' + yearSpan() + ' (p < ' + SIG + ')',
            categories: [['Significant loss', '#d7301f'], ['No significant trend', '#e0e0e0'],
                         ['Significant gain', '#1a9850']]};
  },
  'Interannual variability (CV %, selected years)': function () {
    return {img: state.T.cv, vis: VIS.cv, unit: '%', title: 'Coefficient of variation ' + yearSpan()};
  }
};
var LAYER_NAMES = Object.keys(LAYERS);
state.layer = LAYER_NAMES[0];

// ================================ MAP =======================================
var map = ui.Map();
map.setOptions('HYBRID');
map.style().set('cursor', 'crosshair');
map.setControlVisibility({layerList: true, zoomControl: true, mapTypeControl: true,
                          fullscreenControl: false, drawingToolsControl: false});
map.centerObject(STUDY_AREA, 11);

var legend = ui.Panel({style: {position: 'bottom-left', padding: '6px 10px', width: '240px'}});
map.add(legend);

function setLegend(L) {
  legend.clear();
  legend.add(ui.Label(L.title, {fontWeight: 'bold', fontSize: '12px', margin: '0 0 4px 0'}));
  if (L.categories) {
    L.categories.forEach(function (c) {
      legend.add(ui.Panel([
        ui.Label('', {backgroundColor: c[1], padding: '7px', margin: '0 6px 3px 0'}),
        ui.Label(c[0], {fontSize: '11px', margin: '1px 0 0 0'})
      ], ui.Panel.Layout.flow('horizontal')));
    });
    return;
  }
  var grad = ee.Image.pixelLonLat().select('longitude')
    .multiply((L.vis.max - L.vis.min) / 100).add(L.vis.min);
  legend.add(ui.Thumbnail({
    image: grad.visualize(L.vis),
    params: {bbox: [0, 0, 100, 10], dimensions: '200x12', format: 'png'},
    style: {stretch: 'horizontal', margin: '0', maxHeight: '14px'}
  }));
  var small = {fontSize: '11px', margin: '2px 0 0 0', color: C.muted};
  legend.add(ui.Panel([
    ui.Label(String(L.vis.min), small),
    ui.Label(L.unit || '', {fontSize: '11px', margin: '2px 0 0 0', color: C.muted,
                            stretch: 'horizontal', textAlign: 'center'}),
    ui.Label(String(L.vis.max), small)
  ], ui.Panel.Layout.flow('horizontal'), {stretch: 'horizontal'}));
}

function outline(geom) {
  return ee.Image().byte().paint(ee.FeatureCollection([ee.Feature(geom)]), 1, 2);
}

function drawMap() {
  var L = LAYERS[state.layer]();
  var layers = [
    ui.Map.Layer(L.img, L.vis, L.title),
    ui.Map.Layer(outline(state.region), {palette: ['#ffd400']}, 'Analysis region')
  ];
  if (state.point) layers.push(ui.Map.Layer(state.point, {color: '#ff00ff'}, 'Inspected pixel'));
  map.layers().reset(layers);
  setLegend(L);
}

// =========================== DRAWING TOOLS ==================================
var dt = map.drawingTools();
dt.setShown(false);
dt.setLinked(false);
while (dt.layers().length() > 0) dt.layers().remove(dt.layers().get(0));
dt.layers().add(ui.Map.GeometryLayer({geometries: null, name: 'aoi', color: 'ffd400'}));

function clearDrawing() {
  var g = dt.layers().get(0).geometries();
  while (g.length() > 0) g.remove(g.get(0));
}
function startDrawing() {
  clearDrawing();
  state.drawing = true;
  dt.setShape('polygon');
  dt.draw();
}
function onDrawn() {
  state.drawing = false;
  dt.setShape(null);
  state.region = dt.layers().get(0).getEeObject();
  state.regionName = 'Custom polygon';
  refreshRegion();
}
dt.onDraw(ui.util.debounce(onDrawn, 400));
dt.onEdit(ui.util.debounce(onDrawn, 400));

// ============================ SIDE PANEL ====================================
var side = ui.Panel({style: {width: '480px', padding: '8px'}});

side.add(ui.Label('AGBD Decadal Dynamics, 2014–2025', S.h1));
side.add(ui.Label('Annual 30 m aboveground biomass density predictions, their smoothed decadal ' +
  'trend, and agreement with the 2018 and 2023 reference maps (Mg/ha).', S.sub));

function field(label, widget) { return ui.Panel([ui.Label(label, S.label), widget]); }
function box(widgets) {
  return ui.Panel(widgets, null, {border: '1px solid ' + C.line, padding: '2px 0 8px 0', margin: '4px 8px'});
}

// --- 1. years to analyse ----------------------------------------------------
var yearChecks = {};
var yearGrid = ui.Panel({layout: ui.Panel.Layout.flow('horizontal', true), style: {margin: '0 4px'}});
var yearStatus = ui.Label('', S.warn);
var applyYears = ui.util.debounce(function () {
  var sel = ALL_YEARS.filter(function (y) { return yearChecks[y].getValue(); });
  if (sel.length < MIN_YEARS) {
    yearStatus.setValue('Select at least ' + MIN_YEARS + ' years to compute a trend.');
    return;
  }
  yearStatus.setValue('');
  state.selYears = sel;
  state.T = buildTrend(sel);
  refreshRegion();
}, 700);
ALL_YEARS.forEach(function (y) {
  yearChecks[y] = ui.Checkbox({label: String(y), value: true, onChange: applyYears,
                               style: {margin: '2px 6px', fontSize: '12px'}});
  yearGrid.add(yearChecks[y]);
});
function preset(label, fn) {
  return ui.Button({label: label, style: {margin: '2px 4px', fontSize: '11px'}, onClick: function () {
    ALL_YEARS.forEach(function (y) { yearChecks[y].setValue(fn(y), false); });
    applyYears();
  }});
}
side.add(box([
  ui.Label('1 · Years used for charts and trends', S.label),
  yearGrid,
  ui.Panel([
    preset('All', function () { return true; }),
    preset('2014–2019', function (y) { return y <= 2019; }),
    preset('2020–2025', function (y) { return y >= 2020; }),
    preset('Every other year', function (y) { return (y - START) % 2 === 0; })
  ], ui.Panel.Layout.flow('horizontal', true)),
  yearStatus
]));

// --- 2. smoothing -----------------------------------------------------------
var smoothSelect = ui.Select({
  items: [{label: SMOOTH_LABEL.loess, value: 'loess'}, {label: SMOOTH_LABEL.ma3, value: 'ma3'},
          {label: SMOOTH_LABEL.ma5, value: 'ma5'}, {label: SMOOTH_LABEL.none, value: 'none'}],
  value: state.smooth, style: {stretch: 'horizontal', margin: '0 8px'},
  onChange: function (v) {
    state.smooth = v;
    if (state.layer.indexOf('smoothed') >= 0) drawMap();
    renderTab();
  }
});
var senCheck = ui.Checkbox({label: "Show Sen's slope trend line", value: state.showSen,
  style: {margin: '6px 8px 0 8px', fontSize: '12px'},
  onChange: function (v) { state.showSen = v; renderTab(); }});
side.add(box([field('2 · Smoothed trend', smoothSelect), senCheck]));

// --- 3. map -----------------------------------------------------------------
var yearLabel = ui.Label('Map year: ' + state.year, S.label);
var yearSlider = ui.Slider({
  min: START, max: END, value: state.year, step: 1, style: {stretch: 'horizontal', margin: '0 8px'},
  onChange: function (v) { state.year = v; yearLabel.setValue('Map year: ' + v); drawMap(); renderCards(); }
});
var layerSelect = ui.Select({
  items: LAYER_NAMES, value: state.layer, style: {stretch: 'horizontal', margin: '0 8px'},
  onChange: function (v) { state.layer = v; drawMap(); }
});
var compareSelect = ui.Select({
  items: ALL_YEARS.map(String), value: String(state.compareYear), style: {margin: '0 8px'},
  onChange: function (v) { state.compareYear = parseInt(v, 10); if (state.layer.indexOf('comparison') >= 0) drawMap(); }
});
side.add(box([
  ui.Label('3 · Map', S.label),
  yearLabel, yearSlider,
  field('Layer', layerSelect),
  field('Comparison year (for “Change” layer)', compareSelect)
]));

// --- 4. region & change threshold -------------------------------------------
var REGION_ITEMS = ['Whole study area', 'Custom polygon (draw on map)'];
var regionSelect = ui.Select({
  items: REGION_ITEMS, value: REGION_ITEMS[0], style: {stretch: 'horizontal', margin: '0 8px'},
  onChange: function (v) {
    if (v === REGION_ITEMS[0]) {
      clearDrawing();
      state.region = STUDY_AREA; state.regionName = v; refreshRegion();
    } else if (v === REGION_ITEMS[1]) {
      startDrawing();
    } else {
      clearDrawing();
      state.region = regionsFC.filter(ee.Filter.eq(REGION_NAME_FIELD, v)).geometry();
      state.regionName = v; refreshRegion();
    }
  }
});
if (regionsFC) {
  regionsFC.aggregate_array(REGION_NAME_FIELD).distinct().sort().evaluate(function (names) {
    regionSelect.items().reset(REGION_ITEMS.concat(names || []));
    regionSelect.setValue(REGION_ITEMS[0], false);
  });
}
var thrBox = ui.Textbox({
  value: String(state.changeT), style: {width: '70px', margin: '0 8px'},
  onChange: function (v) {
    var n = parseFloat(v);
    if (!isNaN(n) && n >= 0) {
      state.changeT = n; state.cache.validation = null;
      if (state.tab === 'validation') renderTab();
    }
  }
});
side.add(box([
  field('4 · Analysis region', regionSelect),
  field('Change threshold for loss / gain (Mg/ha)', thrBox)
]));
side.add(ui.Label('Click the map to inspect a pixel.', S.note));

// --- summary cards ----------------------------------------------------------
var regionLabel = ui.Label('', S.h2);
var cardsPanel = ui.Panel({layout: ui.Panel.Layout.flow('horizontal', true), style: {margin: '0 4px'}});
side.add(regionLabel);
side.add(cardsPanel);

function card(label, value, sub, color) {
  return ui.Panel([
    ui.Label(label, {fontSize: '11px', color: C.muted, margin: '0'}),
    ui.Label(value, {fontSize: '18px', fontWeight: 'bold', color: color || C.ink, margin: '2px 0 0 0'}),
    ui.Label(sub || ' ', {fontSize: '10px', color: C.muted, margin: '1px 0 0 0'})
  ], null, {width: '138px', padding: '6px 8px', margin: '4px', border: '1px solid ' + C.line});
}

// --- tabs -------------------------------------------------------------------
var TABS = [['dynamics', 'Decadal dynamics'], ['validation', 'Validation 2018 / 2023'],
            ['inspector', 'Pixel inspector']];
var tabButtons = {};
var tabBar = ui.Panel({layout: ui.Panel.Layout.flow('horizontal'), style: {margin: '12px 4px 0 4px'}});
TABS.forEach(function (t) {
  tabButtons[t[0]] = ui.Button({label: t[1], style: {margin: '0 2px'}, onClick: function () { selectTab(t[0]); }});
  tabBar.add(tabButtons[t[0]]);
});
var content = ui.Panel({style: {margin: '0'}});
side.add(tabBar);
side.add(content);

function selectTab(id) {
  state.tab = id;
  TABS.forEach(function (t) {
    tabButtons[t[0]].style().set('color', t[0] === id ? C.accent : C.muted);
  });
  renderTab();
}
function renderTab() {
  content.clear();
  if (state.tab === 'dynamics') renderDynamics();
  else if (state.tab === 'validation') renderValidation();
  else renderInspector();
}
function loading(panel, text) { panel.add(ui.Label(text || 'Computing…', S.muted)); }

// ============================ COMPUTATIONS ==================================
function regionStats(region, T) {
  var pctR = ee.Reducer.mean().combine(ee.Reducer.percentile([10, 50, 90]), null, true);
  return ee.Dictionary({
    stats: rr(pred, pctR, region),                          // all years (charts filter client-side)
    stock: rr(pred.multiply(PIXEL_HA), ee.Reducer.sum(), region),
    count: rr(pred.select(0), ee.Reducer.count(), region).get(PRED_BANDS[0]),
    refm: rr(ref, ee.Reducer.mean(), region),
    slope: rr(T.slope, ee.Reducer.mean(), region).get('slope'),
    cv: rr(T.cv, ee.Reducer.mean(), region).get('cv'),
    cls: rr(T.cls, ee.Reducer.frequencyHistogram(), region).get('trend_class'),
    epoch: rr(T.first.addBands(T.last), ee.Reducer.mean(), region),
    hist: rr(T.first.addBands(T.last), ee.Reducer.fixedHistogram(0, 300, 30), region)
  });
}

function validationStats(y, region) {
  var p = pred.select(b(y)).toFloat().rename('pred');
  var r = ref.select('r' + y).toFloat().rename('ref');
  var d = p.subtract(r);
  var rp = r.addBands(p);
  var errs = rp.addBands(d.rename('d')).addBands(d.abs().rename('ad')).addBands(d.pow(2).rename('d2'));
  var pts = rp.sample({region: region, projection: PROJ, numPixels: N_SCATTER, seed: 7, geometries: false})
    .limit(N_SCATTER);
  return ee.Dictionary({
    m: rr(errs, ee.Reducer.mean(), region),
    n: rr(p, ee.Reducer.count(), region).get('pred'),
    varRef: rr(r, ee.Reducer.variance(), region).get('ref'),
    fit: rr(rp, ee.Reducer.linearFit(), region),
    cor: rr(rp, ee.Reducer.pearsonsCorrelation(), region),
    hist: rr(rp, ee.Reducer.fixedHistogram(0, 300, 30), region),
    pts: pts.reduceColumns(ee.Reducer.toList(2), ['ref', 'pred']).get('list')
  });
}

function changeAgreement(region, T) {
  var a = REF_YEARS[0], c = REF_YEARS[1];
  var dp = pred.select(b(c)).subtract(pred.select(b(a))).toFloat().rename('dp');
  var dr = ref.select('r' + c).subtract(ref.select('r' + a)).toFloat().rename('dr');
  function cls(d) { return ee.Image(1).where(d.lt(-T), 0).where(d.gt(T), 2); } // 0 loss,1 stable,2 gain
  var code = cls(dr).multiply(3).add(cls(dp)).toInt().rename('code').updateMask(COMMON);
  return ee.Dictionary({
    hist: rr(code, ee.Reducer.frequencyHistogram(), region).get('code'),
    means: rr(dp.addBands(dr), ee.Reducer.mean(), region),
    cor: rr(dr.addBands(dp), ee.Reducer.pearsonsCorrelation(), region).get('correlation')
  });
}

// ============================== REFRESH =====================================
function refreshRegion() {
  var token = ++state.token;
  var keepValidation = state.cache.validation && state.cache.validationRegion === state.region;
  var v = keepValidation ? state.cache.validation : null;
  state.cache = {validation: v, validationRegion: v ? state.region : null};
  regionLabel.setValue('Summary · ' + state.regionName + ' · trend years ' + yearSpan() +
                       ' (' + state.selYears.length + ')');
  drawMap();
  cardsPanel.clear(); loading(cardsPanel);
  renderTab();
  regionStats(state.region, state.T).evaluate(function (s, err) {
    if (token !== state.token) return;               // stale result
    if (err) { cardsPanel.clear(); cardsPanel.add(ui.Label('Error: ' + err, {color: C.red})); return; }
    state.cache.region = s;
    renderCards();
    if (state.tab === 'dynamics') renderTab();
  });
}

function meanSeries(s) {
  var xs = state.selYears;
  return {xs: xs, ys: xs.map(function (y) { return s.stats[b(y) + '_mean']; })};
}

function renderCards() {
  var s = state.cache.region;
  if (!s) return;
  cardsPanel.clear();
  var y = state.year, cls = s.cls || {};
  var nLoss = cls['-1'] || 0, nStable = cls['0'] || 0, nGain = cls['1'] || 0;
  var tot = (nLoss + nStable + nGain) || 1;
  var ms = meanSeries(s), t = senMK(ms.xs, ms.ys);
  var avg = ms.ys.reduce(function (a, v) { return a + v; }, 0) / ms.ys.length;
  var epochPct = (s.epoch.last - s.epoch.first) / s.epoch.first * 100;
  cardsPanel.add(card('Mean AGBD ' + y, fmt(s.stats[b(y) + '_mean'], 1), 'Mg/ha'));
  cardsPanel.add(card('Biomass stock ' + y, fmt(s.stock[b(y)] / 1e6, 3), 'Tg (10¹² g)'));
  cardsPanel.add(card('Area analysed', fmt(s.count * PIXEL_HA / 100, 1), 'km² valid pixels'));
  cardsPanel.add(card('Regional trend', signed(t.slope, 2), 'Mg/ha/yr (' + signed(t.slope / avg * 100, 1) +
    '%/yr), MK p ' + fmt(t.p, 2), t.p < SIG ? (t.slope < 0 ? C.red : C.green) : C.ink));
  cardsPanel.add(card('Epoch change', pct(epochPct), 'last ' + state.T.e + ' vs first ' + state.T.e + ' sel. yrs'));
  cardsPanel.add(card('Sig. loss / gain', pct(nLoss / tot * 100, 0) + ' / ' + pct(nGain / tot * 100, 0),
    'share of pixels, p < ' + SIG));
}

// ============================ TAB: DYNAMICS =================================
function renderDynamics() {
  var s = state.cache.region;
  if (!s) { loading(content); return; }
  var xs = state.selYears;
  var ms = meanSeries(s), sm = smoothSeries(xs, ms.ys), t = senMK(xs, ms.ys);
  var avg = ms.ys.reduce(function (a, v) { return a + v; }, 0) / ms.ys.length;

  // --- main trend chart ---
  content.add(ui.Label('Regional AGBD trend, ' + yearSpan(), S.h2));
  content.add(ui.Label("Sen's slope " + signed(t.slope, 2) + ' Mg/ha/yr (' + signed(t.slope / avg * 100, 2) +
    ' %/yr) · Mann–Kendall z ' + fmt(t.z, 2) + ', p ' + fmt(t.p, 3) + ' → ' +
    (t.p < SIG ? 'significant ' + (t.slope < 0 ? 'decline' : 'increase') : 'no significant monotonic trend'),
    S.muted));
  var cols = [['Year', 'number'], ['P10', 'number'], ['P90', 'number'], ['Annual mean', 'number'],
              ['Reference mean', 'number']];
  var series = {
    0: {color: C.light, lineDashStyle: [4, 4], lineWidth: 1},
    1: {color: C.light, lineDashStyle: [4, 4], lineWidth: 1},
    2: {color: C.dark, lineWidth: sm ? 1 : 2, pointSize: 5},
    3: {color: C.ref, lineWidth: 0, pointSize: 10, pointShape: 'diamond'}
  };
  if (sm) { cols.push(['Smoothed: ' + SMOOTH_LABEL[state.smooth], 'number']);
            series[cols.length - 2] = {color: C.smooth, lineWidth: 3, pointSize: 0}; }
  if (state.showSen) { cols.push(["Sen's slope line", 'number']);
                       series[cols.length - 2] = {color: C.sen, lineWidth: 2, lineDashStyle: [8, 4], pointSize: 0}; }
  var rows = xs.map(function (y, i) {
    var r = (REF_YEARS.indexOf(y) >= 0 && s.refm['r' + y] !== undefined) ? s.refm['r' + y] : null;
    var row = [y, s.stats[b(y) + '_p10'], s.stats[b(y) + '_p90'], ms.ys[i], r];
    if (sm) row.push(sm[i]);
    if (state.showSen) row.push(t.line[i]);
    return row;
  });
  content.add(ui.Chart(table(cols, rows), 'LineChart', {
    height: 300, legend: {position: 'bottom', maxLines: 3}, interpolateNulls: false,
    hAxis: {format: '####', ticks: xs}, vAxis: {title: 'AGBD (Mg/ha)'},
    chartArea: {left: 50, right: 10, top: 10, bottom: 80}, series: series
  }));
  content.add(ui.Label('Dashed green: P10 / P90 across pixels. Red diamonds: reference mean over the same pixels.',
    S.note));

  // --- year-on-year change ---
  content.add(ui.Label('Change between consecutive selected years', S.h2));
  var dRows = [];
  for (var i = 1; i < xs.length; i++) {
    var dv = ms.ys[i] - ms.ys[i - 1];
    dRows.push([xs[i - 1] + '→' + xs[i], dv, dv < 0 ? 'color: ' + C.red : 'color: ' + C.green]);
  }
  content.add(ui.Chart({
    cols: [{label: 'Interval', type: 'string'}, {label: 'Δ mean AGBD', type: 'number'},
           {type: 'string', role: 'style'}],
    rows: dRows.map(function (r) { return {c: [{v: r[0]}, {v: r[1]}, {v: r[2]}]}; })
  }, 'ColumnChart', {
    height: 200, legend: {position: 'none'}, vAxis: {title: 'Mg/ha'},
    hAxis: {slantedText: true, slantedTextAngle: 45, textStyle: {fontSize: 10}},
    chartArea: {left: 50, right: 10, top: 10, bottom: 60}
  }));

  // --- stock ---
  content.add(ui.Label('Total aboveground biomass stock', S.h2));
  var stock = xs.map(function (y) { return s.stock[b(y)] / 1e6; });
  var smStock = smoothSeries(xs, stock);
  var sCols = [['Year', 'number'], ['Stock (Tg)', 'number']];
  if (smStock) sCols.push(['Smoothed', 'number']);
  content.add(ui.Chart(table(sCols, xs.map(function (y, k) {
    return smStock ? [y, stock[k], smStock[k]] : [y, stock[k]];
  })), 'ComboChart', {
    height: 210, seriesType: 'bars', legend: {position: 'bottom'},
    series: {0: {color: C.green}, 1: {type: 'line', color: C.smooth, lineWidth: 3}},
    hAxis: {format: '####', ticks: xs}, vAxis: {title: 'Tg'},
    chartArea: {left: 50, right: 10, top: 10, bottom: 50}
  }));

  // --- per-pixel trend classes ---
  content.add(ui.Label('Per-pixel trend ' + yearSpan() + ' (share of area)', S.h2));
  var cls = s.cls || {};
  content.add(ui.Chart(table([['Class', 'string'], ['Pixels', 'number']], [
    ['Significant loss', cls['-1'] || 0], ['No significant trend', cls['0'] || 0],
    ['Significant gain', cls['1'] || 0]]), 'PieChart', {
    height: 200, pieHole: 0.5, colors: ['#d7301f', '#bdbdbd', '#1a9850'],
    legend: {position: 'right'}, chartArea: {left: 10, right: 10, top: 10, bottom: 10}
  }));
  content.add(ui.Label("Sen's slope per pixel over the selected years; significance from the Pearson " +
    'correlation of AGBD with year (p < ' + SIG + '). Mean interannual CV: ' + pct(s.cv) +
    ', regional mean Sen\'s slope of pixels: ' + signed(s.slope, 2) + ' Mg/ha/yr.', S.note));

  // --- distribution shift ---
  var e = state.T.e;
  content.add(ui.Label('Distribution shift: first vs last ' + e + ' selected years', S.h2));
  content.add(histChart(s.hist.first, s.hist.last,
    xs.slice(0, e).join(', '), xs.slice(-e).join(', '), [C.light, C.dark]));
}

// fixedHistogram arrays [[bucketMin, count], ...] -> % of pixels per bucket
function histChart(h1, h2, n1, n2, colors) {
  function tot(h) { return h.reduce(function (a, r) { return a + r[1]; }, 0) || 1; }
  var t1 = tot(h1), t2 = tot(h2);
  var rows = h1.map(function (r, i) { return [r[0] + 5, r[1] / t1 * 100, h2[i][1] / t2 * 100]; });
  return ui.Chart(table([['AGBD (Mg/ha)', 'number'], [n1, 'number'], [n2, 'number']], rows), 'AreaChart', {
    height: 200, colors: colors, legend: {position: 'bottom'}, areaOpacity: 0.25,
    hAxis: {title: 'AGBD (Mg/ha, 10 Mg/ha bins)'}, vAxis: {title: '% of pixels'},
    chartArea: {left: 50, right: 10, top: 10, bottom: 70}
  });
}

// =========================== TAB: VALIDATION ================================
function metricsOf(o) {
  var r = o.cor.correlation, rmse = Math.sqrt(o.m.d2);
  return {n: o.n, refMean: o.m.ref, predMean: o.m.pred, r2: r * r, rmse: rmse, mae: o.m.ad,
          bias: o.m.d, rmsePct: rmse / o.m.ref * 100, r: r, r2_11: 1 - o.m.d2 / o.varRef,
          slope: o.fit.scale, intercept: o.fit.offset};
}

function renderValidation() {
  var v = state.cache.validation;
  if (!v) {
    loading(content, 'Computing validation statistics…');
    var token = state.token, region = state.region;
    ee.Dictionary({
      a: validationStats(REF_YEARS[0], region),
      b: validationStats(REF_YEARS[1], region),
      chg: changeAgreement(region, state.changeT)
    }).evaluate(function (res, err) {
      if (token !== state.token) return;
      if (err) { content.clear(); content.add(ui.Label('Error: ' + err, {color: C.red})); return; }
      state.cache.validation = res;
      state.cache.validationRegion = region;
      if (state.tab === 'validation') renderTab();
    });
    return;
  }
  var M = [metricsOf(v.a), metricsOf(v.b)];

  // --- headline metrics: R², RMSE, MAE per year ---
  content.add(ui.Label('Predicted vs reference AGBD · ' + state.regionName, S.h2));
  REF_YEARS.forEach(function (y, i) {
    var m = M[i];
    content.add(ui.Label(String(y), {fontSize: '13px', fontWeight: 'bold', color: C.ink, margin: '8px 8px 0 8px'}));
    content.add(ui.Panel([
      card('R²', fmt(m.r2, 3), 'r = ' + fmt(m.r, 3), C.accent),
      card('RMSE', fmt(m.rmse, 2), 'Mg/ha (' + fmt(m.rmsePct, 0) + '% of ref. mean)', C.accent),
      card('MAE', fmt(m.mae, 2), 'Mg/ha · bias ' + signed(m.bias, 2), C.accent)
    ], ui.Panel.Layout.flow('horizontal', true), {margin: '0 4px'}));
  });

  // --- full table ---
  content.add(ui.Label('All metrics', S.h2));
  var defs = [['Pixels (n)', 'n', 0], ['R² (squared Pearson r)', 'r2', 3], ['RMSE (Mg/ha)', 'rmse', 2],
              ['MAE (Mg/ha)', 'mae', 2], ['Bias, pred − ref (Mg/ha)', 'bias', 2],
              ['Relative RMSE (%)', 'rmsePct', 1], ['Pearson r', 'r', 3],
              ['R² vs 1:1 line (1 − SSE/SST)', 'r2_11', 3], ['Reference mean (Mg/ha)', 'refMean', 2],
              ['Predicted mean (Mg/ha)', 'predMean', 2], ['OLS slope (pred ~ ref)', 'slope', 3],
              ['OLS intercept (Mg/ha)', 'intercept', 2]];
  content.add(ui.Chart(table([['Metric', 'string'], [String(REF_YEARS[0]), 'string'], [String(REF_YEARS[1]), 'string']],
    defs.map(function (d) { return [d[0], fmt(M[0][d[1]], d[2]), fmt(M[1][d[1]], d[2])]; })), 'Table', {}));
  content.add(ui.Label('R² is the squared Pearson correlation (how much variance is explained). ' +
    '“R² vs 1:1” also penalises bias: it is 1 only when predictions equal the reference.', S.note));

  // --- R² / RMSE / MAE side-by-side bars ---
  content.add(ui.Chart(table([['Metric', 'string'], [String(REF_YEARS[0]), 'number'], [String(REF_YEARS[1]), 'number']],
    [['RMSE (Mg/ha)', M[0].rmse, M[1].rmse], ['MAE (Mg/ha)', M[0].mae, M[1].mae],
     ['|Bias| (Mg/ha)', Math.abs(M[0].bias), Math.abs(M[1].bias)]]), 'BarChart', {
    height: 170, colors: ['#74a9cf', '#045a8d'], legend: {position: 'bottom'},
    chartArea: {left: 100, right: 10, top: 10, bottom: 40}, hAxis: {minValue: 0}
  }));

  // --- scatter + histograms ---
  [[REF_YEARS[0], v.a, M[0]], [REF_YEARS[1], v.b, M[1]]].forEach(function (e) {
    content.add(ui.Label('Scatter ' + e[0] + ' (' + e[1].pts.length + ' sampled pixels) · R² ' + fmt(e[2].r2, 3) +
      ' · RMSE ' + fmt(e[2].rmse, 1) + ' · MAE ' + fmt(e[2].mae, 1), S.h2));
    content.add(scatterChart(e[1].pts));
    content.add(histChart(e[1].hist.ref, e[1].hist.pred, 'Reference ' + e[0], 'Predicted ' + e[0], [C.ref, C.dark]));
  });

  // --- change agreement 2018 -> 2023 ---
  var c = v.chg, h = c.hist || {};
  var tot = 0; Object.keys(h).forEach(function (k) { tot += h[k]; });
  tot = tot || 1;
  var lbl = ['Loss', 'Stable', 'Gain'];
  var agree = ((h['0'] || 0) + (h['4'] || 0) + (h['8'] || 0)) / tot * 100;
  content.add(ui.Label('Change ' + REF_YEARS[0] + ' → ' + REF_YEARS[1] + ': predicted vs reference', S.h2));
  content.add(ui.Label('Mean Δ reference ' + signed(c.means.dr, 2) + ' Mg/ha · mean Δ predicted ' +
    signed(c.means.dp, 2) + ' Mg/ha · r(Δ) ' + fmt(c.cor, 3) + ' · direction agreement ' + pct(agree) +
    ' (threshold ±' + state.changeT + ' Mg/ha)', S.muted));
  var rows = [0, 1, 2].map(function (i) {
    return ['Reference: ' + lbl[i]].concat([0, 1, 2].map(function (j) {
      return pct((h[String(i * 3 + j)] || 0) / tot * 100);
    }));
  });
  content.add(ui.Chart(table([['% of pixels', 'string'], ['Pred: Loss', 'string'],
    ['Pred: Stable', 'string'], ['Pred: Gain', 'string']], rows), 'Table', {}));
  content.add(ui.Label('Diagonal cells = predicted and reference change agree in direction.', S.note));
}

function scatterChart(pts) {
  var mx = 0;
  pts.forEach(function (p) { mx = Math.max(mx, p[0], p[1]); });
  mx = Math.ceil(mx / 10) * 10 || 10;
  var rows = pts.map(function (p) { return [p[0], p[1], null]; });
  rows.push([0, null, 0]); rows.push([mx, null, mx]);
  return ui.Chart(table([['Reference (Mg/ha)', 'number'], ['Pixels', 'number'], ['1:1 line', 'number']], rows),
    'ScatterChart', {
      height: 290, legend: {position: 'bottom'}, dataOpacity: 0.35,
      hAxis: {title: 'Reference AGBD (Mg/ha)', viewWindow: {min: 0, max: mx}},
      vAxis: {title: 'Predicted AGBD (Mg/ha)', viewWindow: {min: 0, max: mx}},
      chartArea: {left: 55, right: 10, top: 10, bottom: 70},
      series: {0: {color: C.green, pointSize: 2}, 1: {color: C.ref, pointSize: 0, lineWidth: 1.5}},
      trendlines: {0: {color: C.accent, lineWidth: 2, showR2: true, visibleInLegend: true, labelInLegend: 'OLS fit'}}
    });
}

// ============================ TAB: INSPECTOR ================================
map.onClick(function (c) {
  if (state.drawing) return;
  state.point = ee.Geometry.Point([c.lon, c.lat]);
  state.pointLL = c;
  drawMap();
  selectTab('inspector');
});

function renderInspector() {
  if (!state.point) {
    content.add(ui.Label('Click anywhere on the map to see that pixel\'s AGBD trajectory over the ' +
      'selected years, its smoothed trend and its reference values.', S.muted));
    return;
  }
  loading(content);
  var ll = state.pointLL, pt = state.point;
  pred.addBands(ref).reduceRegion({reducer: ee.Reducer.first(), geometry: pt, crs: PROJ})
    .evaluate(function (v, err) {
      if (state.tab !== 'inspector' || pt !== state.point) return;
      content.clear();
      content.add(ui.Label('Pixel at ' + ll.lat.toFixed(5) + '°, ' + ll.lon.toFixed(5) + '°', S.h2));
      if (err || !v || v[PRED_BANDS[0]] === null || v[PRED_BANDS[0]] === undefined) {
        content.add(ui.Label('No valid data here (outside the common valid footprint).', S.muted));
        return;
      }
      var xs = state.selYears, ys = xs.map(function (y) { return v[b(y)]; });
      var sm = smoothSeries(xs, ys), t = senMK(xs, ys);
      var cols = [['Year', 'number'], ['Predicted', 'number'], ['Reference', 'number']];
      var series = {0: {color: C.dark, lineWidth: sm ? 1 : 2, pointSize: 5},
                    1: {color: C.ref, lineWidth: 0, pointSize: 10, pointShape: 'diamond'}};
      if (sm) { cols.push(['Smoothed', 'number']); series[cols.length - 2] = {color: C.smooth, lineWidth: 3, pointSize: 0}; }
      if (state.showSen) { cols.push(["Sen's slope line", 'number']);
                           series[cols.length - 2] = {color: C.sen, lineWidth: 2, lineDashStyle: [8, 4], pointSize: 0}; }
      var rows = xs.map(function (y, i) {
        var r = v['r' + y];
        var row = [y, ys[i], (r === undefined || r === null) ? null : r];
        if (sm) row.push(sm[i]);
        if (state.showSen) row.push(t.line[i]);
        return row;
      });
      content.add(ui.Chart(table(cols, rows), 'LineChart', {
        height: 260, legend: {position: 'bottom'}, interpolateNulls: false,
        hAxis: {format: '####', ticks: xs}, vAxis: {title: 'AGBD (Mg/ha)'},
        chartArea: {left: 50, right: 10, top: 10, bottom: 60}, series: series
      }));
      var refTxt = REF_YEARS.map(function (y) {
        return y + ': ref ' + fmt(v['r' + y], 1) + ' vs pred ' + fmt(v[b(y)], 0);
      }).join(' · ');
      content.add(ui.Label("Sen's slope " + signed(t.slope, 2) + ' Mg/ha/yr · Mann–Kendall p ' + fmt(t.p, 3) +
        ' (' + yearSpan() + ')', S.muted));
      content.add(ui.Label(refTxt, S.muted));
    });
}

// ================================ INIT ======================================
ui.root.clear();
ui.root.add(ui.SplitPanel({firstPanel: side, secondPanel: map, orientation: 'horizontal'}));
selectTab('dynamics');
refreshRegion();
