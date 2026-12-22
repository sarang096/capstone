// ============================================================
//  SAR EXTENT + FwDET DEPTH  —  v4
//  Cyclones : Vardah, Nivar, Mandous, Michaung
//  Region   : Chennai, India
//
//  CHANGES FROM v2 — diagnosed directly from exported road
//  datasets across two real runs, not guesswork:
//
//  1. DEM-ZERO ARTIFACT MASK (kept — confirmed working)
//     133 wet points had elevation_m == 0.0 exactly, mean depth
//     7.59m (max 9.93m) among them — vs 0.76m mean for elevation>0
//     points. Depth = WSE − DEM, so a DEM reading exactly 0 makes
//     depth equal the ENTIRE water surface elevation. This is a
//     MERIT nodata/coastal-fill artifact (real terrain doesn't sit
//     at exactly 0.0 to full float precision), concentrated near
//     the Royapuram/harbor area. Masked out BEFORE boundary
//     extraction and depth calculation, not after — so these cells
//     can no longer seed the inward fill with a bogus elevation
//     that then contaminates neighboring flood pixels either.
//     Result on Mandous: wet-points-with-elevation==0 went 133->0,
//     max depth 9.93m->8.34m. Working as intended, kept.
//
//  2. BOUNDARY SLOPE THRESHOLD — REVERTED to 0.5% (v2's original)
//     A v3 attempt tightened this to 0.2% to address a slope/depth
//     correlation. Re-tested like-for-like (both runs with the
//     DEM-zero mask applied, so comparing the same population):
//       0.5% threshold: corr=0.448, 7370 wet pts, coverage 35.4%
//       0.2% threshold: corr=0.395, 6143 wet pts, coverage 29.0%
//     Tightening bought a ~12% correlation reduction at the cost
//     of 17% fewer labelled points AND systematically deeper
//     depths (median +29%, 0.408m->0.527m) — fewer anchors means
//     the fill averages boundary elevations from farther away,
//     which sit higher, pushing interior WSE up. For a routing
//     dataset, losing coverage and inflating depth is the wrong
//     trade for a modest correlation gain. REVERTED to 0.5%.
//
//     The remaining ~0.4-0.47 depth/slope correlation is NOT an
//     anchor-selection problem — it persisted across every
//     threshold tested. It's the iterative focal-mean fill itself
//     (the cost-distance-allocation approximation described in the
//     header below): on sloped terrain it averages boundary
//     elevations spanning a wider range than a true nearest-
//     boundary value would, biasing interior WSE upward. No amount
//     of anchor filtering fixes a bias in the fill mechanism. If
//     this matters for your writeup, the real fix is running
//     official FwDET (QGIS/ArcGIS plugin, true nearest-boundary
//     cost allocation) on the exported SAR masks instead of this
//     GEE approximation — not further parameter tuning here.
//
//  Everything else (SAR extent, inward fill mechanics, context
//  covariates, exports) is UNCHANGED from v2.
// ============================================================


// ─────────────────────────────────────────────────────────────
// 1. CONFIG
// ─────────────────────────────────────────────────────────────
var chennai       = ee.Geometry.Rectangle([79.95, 12.85, 80.40, 13.25]);
var EXPORT_FOLDER = 'v1_chennai';

var NDR_THRESHOLD = -0.25;
var HAND_LIMIT    = 10;
var FILTER_RADIUS = 30;

var DEM_SOURCE = 'MERIT';

// REVERTED to 0.5 (v2 original) — see header note #2 for why the
// 0.2 attempt was rolled back.
var BOUNDARY_SLOPE_THRESHOLD_PCT = 0.5;

var BOUNDARY_SMOOTH_ITERATIONS = 10;
var FILL_ITERATIONS = 40;
var FILL_RADIUS_PX  = 2;
var MIN_DEPTH_M = 0.05;

Map.centerObject(chennai, 11);
Map.setOptions('HYBRID');


// ─────────────────────────────────────────────────────────────
// 2. STATIC LAYERS
// ─────────────────────────────────────────────────────────────
var merit = ee.Image('MERIT/Hydro/v1_0_1');

var dem = (DEM_SOURCE === 'MERIT')
  ? merit.select('elv').clip(chennai).rename('elevation')
  : ee.Image('USGS/SRTMGL1_003').clip(chennai).rename('elevation');

print('DEM source in use:', DEM_SOURCE);

// ── NEW: DEM validity mask ─────────────────────────────────
// Excludes cells reading EXACTLY 0.0 — real terrain elevation
// essentially never lands on exact zero at float precision, so
// this is almost certainly nodata/coastal fill rather than sea-
// level ground truth. Confirmed against the Mandous export: every
// 9m+ depth point had elevation_m == 0.0.
// CAVEAT: this is a heuristic, not a proper nodata-flag check —
// MERIT's actual nodata sentinel wasn't available to verify
// directly. If genuine sea-level terrain exists in your AOI and
// happens to read exactly 0.0, it will also get excluded (no
// depth assigned there) rather than risk another blow-up. Given
// the alternative is a repeat of the 9m artifact, this trade-off
// is intentional.
var dem_valid = dem.neq(0);
dem = dem.updateMask(dem_valid);

var slope_deg = ee.Terrain.slope(dem);
var slope_pct = slope_deg.multiply(Math.PI / 180).tan().multiply(100)
                  .rename('slope_pct');

var hand      = merit.select('hnd').clip(chennai);
var hand_mask = hand.lt(HAND_LIMIT);

var jrc             = ee.Image('JRC/GSW1_4/GlobalSurfaceWater');
var permanent_water = jrc.select('seasonality').gte(10).unmask(0);
var not_permanent   = permanent_water.not();

var CELL_AREA_KM2 = 0.068;
var drainArea_km2 = ee.Image('WWF/HydroSHEDS/15ACC').clip(chennai)
                      .multiply(CELL_AREA_KM2);


// ─────────────────────────────────────────────────────────────
// 3. CYCLONE CATALOGUE (unchanged)
// ─────────────────────────────────────────────────────────────
var cyclones = [
  {
    name: 'Vardah',
    sar_pre_start: '2016-11-15', sar_pre_end: '2016-12-11',
    sar_post_start: '2016-12-12', sar_post_end: '2016-12-20',
    sar_note: '6-day revisit (S1A+S1B). Chennai hit directly 12 Dec.',
    gpm_start: '2016-12-08', gpm_end: '2016-12-13',
    CN_base: 85,
    documented_max_depth_m: 2.2
  },
  {
    name: 'Nivar',
    sar_pre_start: '2020-11-10', sar_pre_end: '2020-11-23',
    sar_post_start: '2020-11-26', sar_post_end: '2020-12-04',
    sar_note: '6-day revisit (S1A+S1B). Chennai rain/flood 24-26 Nov.',
    gpm_start: '2020-11-23', gpm_end: '2020-11-28',
    CN_base: 87,
    documented_max_depth_m: 2.5
  },
  {
    name: 'Mandous',
    sar_pre_start: '2022-11-24', sar_pre_end: '2022-12-07',
    sar_post_start: '2022-12-09', sar_post_end: '2022-12-25',
    sar_note: '12-day revisit (S1A only). Observed pre=5 Dec, post=17 Dec — 8 days after the 9 Dec peak.',
    gpm_start: '2022-12-07', gpm_end: '2022-12-11',
    CN_base: 74,
    documented_max_depth_m: 1.6
  },
  {
    name: 'Michaung',
    sar_pre_start: '2023-11-20', sar_pre_end: '2023-12-02',
    sar_post_start: '2023-12-04', sar_post_end: '2023-12-31',
    sar_note: 'S1A only. Chennai peak 4 Dec (landfall Bapatla AP, 5 Dec). Post-window widened to end-Dec — check the returned date against 4 Dec.',
    gpm_start: '2023-12-01', gpm_end: '2023-12-06',
    CN_base: 90,
    documented_max_depth_m: 3.2
  }
];


// ─────────────────────────────────────────────────────────────
// 4. SAR HELPERS (unchanged)
// ─────────────────────────────────────────────────────────────
function toLinear(image) {
  return ee.Image(10).pow(image.divide(10))
    .copyProperties(image, ['system:time_start']);
}

function applySpeckleFilter(image) {
  return image.focal_median({
    radius: FILTER_RADIUS, units: 'meters', kernelType: 'circle'
  });
}

function getS1Collection(startDate, endDate) {
  return ee.ImageCollection('COPERNICUS/S1_GRD')
    .filterBounds(chennai)
    .filterDate(startDate, endDate)
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'))
    .select(['VV', 'VH']);
}


// ─────────────────────────────────────────────────────────────
// 5. FwDET DEPTH
//    CHANGED: now takes demValidMask and excludes invalid-DEM
//    cells from boundary extraction, the inward fill, AND the
//    final depth — not just filtered out afterward.
// ─────────────────────────────────────────────────────────────
function fwdetDepth(floodBinary, demImg, slopePctImg, demValidMask) {

  // Flood extent restricted to valid DEM cells only — an invalid-
  // DEM cell can no longer be treated as "inside the flood" for
  // fill purposes, so it can't act as a sink that pulls a bad
  // elevation value into its neighbors.
  var floodBool = floodBinary.eq(1).and(demValidMask);

  // ── 5.1  BOUNDARY EXTRACTION ──────────────────────────────
  var eroded   = floodBinary.focal_min({
    radius: 1, units: 'pixels', kernelType: 'square'
  });
  var boundary = floodBinary.and(eroded.not());

  // ── 5.2  BOUNDARY FILTERING (slope + DEM validity) ────────
  var boundaryFiltered = boundary
    .and(slopePctImg.lte(BOUNDARY_SLOPE_THRESHOLD_PCT))
    .and(demValidMask);   // NEW: never anchor on an invalid DEM cell

  // ── 5.3  BOUNDARY ELEVATION + SMOOTHING ───────────────────
  var bElev = demImg.updateMask(boundaryFiltered);

  var bSmooth = bElev.focal_mean({
    radius:     1,
    units:      'pixels',
    kernelType: 'square',
    iterations: BOUNDARY_SMOOTH_ITERATIONS
  }).updateMask(boundaryFiltered);

  // ── 5.4  INWARD PROPAGATION ────────────────────────────────
  var wse = bSmooth;
  for (var i = 0; i < FILL_ITERATIONS; i++) {
    var expanded = wse.focal_mean({
      radius: FILL_RADIUS_PX, units: 'pixels', kernelType: 'square'
    });
    wse = wse.unmask(expanded).updateMask(floodBool);
  }
  wse = wse.rename('wse_m');

  // ── 5.5  DEPTH ────────────────────────────────────────────
  // updateMask(demValidMask) again here as a final belt-and-
  // braces guard, in case demImg itself is used unmasked anywhere
  // upstream.
  var depth = wse.subtract(demImg).max(0)
                .updateMask(demValidMask)
                .rename('flood_depth_m');

  return { depth: depth, wse: wse, boundary: boundaryFiltered };
}


// ─────────────────────────────────────────────────────────────
// 6. PER-CYCLONE PROCESSING
// ─────────────────────────────────────────────────────────────
cyclones.forEach(function(c) {

  print('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━ ' + c.name);
  print(c.name + ' SAR note:', c.sar_note);

  var preCol  = getS1Collection(c.sar_pre_start,  c.sar_pre_end);
  var postCol = getS1Collection(c.sar_post_start, c.sar_post_end);

  var preCount  = preCol.size().getInfo();
  var postCount = postCol.size().getInfo();

  print(c.name + ' SAR PRE count / dates:', preCount,
    preCol.aggregate_array('system:time_start')
      .map(function(t){ return ee.Date(t).format('YYYY-MM-dd'); }).getInfo());
  print(c.name + ' SAR POST count / dates:', postCount,
    postCol.aggregate_array('system:time_start')
      .map(function(t){ return ee.Date(t).format('YYYY-MM-dd'); }).getInfo());

  if (preCount === 0 || postCount === 0) {
    print('⚠️  SKIPPING ' + c.name + ' — SAR window has 0 images.');
    return;
  }

  var pre  = applySpeckleFilter(preCol.map(toLinear).mean().clip(chennai));
  var post = applySpeckleFilter(postCol.map(toLinear).mean().clip(chennai));

  var ndr_vv = post.select('VV').subtract(pre.select('VV'))
                 .divide(post.select('VV').add(pre.select('VV')).max(1e-10));
  var ndr_vh = post.select('VH').subtract(pre.select('VH'))
                 .divide(post.select('VH').add(pre.select('VH')).max(1e-10));

  var sar_mask = ndr_vv.lt(NDR_THRESHOLD).or(ndr_vh.lt(NDR_THRESHOLD))
    .updateMask(hand_mask)
    .updateMask(not_permanent)
    .unmask(0).toByte()
    .rename('sar_flood_binary');

  print(c.name + ' — SAR flooded pixels:',
    sar_mask.reduceRegion({
      reducer: ee.Reducer.sum(), geometry: chennai, scale: 90, maxPixels: 1e13
    }));

  // ═══ FwDET DEPTH, now DEM-validity aware ══════════════════
  var fw = fwdetDepth(sar_mask, dem, slope_pct, dem_valid);

  // wse_assigned: 1 where FwDET's inward fill actually produced a
  // water-surface value, 0/masked where it never reached. Needed
  // downstream to tell "real depth of 0" apart from "no estimate,
  // unmask(0) just wrote a zero" — the two are otherwise
  // indistinguishable in the exported flood_depth_m band alone.
  var wse_assigned = fw.wse.mask().rename('wse_assigned');

  var flood_depth = fw.depth
    .where(permanent_water, 0)
    .updateMask(fw.depth.gte(MIN_DEPTH_M))
    .rename('flood_depth_m');

  // ═══ DIAGNOSTICS ═══════════════════════════════════════════
  print(c.name + ' — FwDET depth mean (m):',
    flood_depth.reduceRegion({ reducer: ee.Reducer.mean(), geometry: chennai, scale: 90, maxPixels: 1e13 }));

  print(c.name + ' — FwDET depth MAX (m)  [documented max = ' +
        c.documented_max_depth_m + ' m, VALIDATION ONLY]:',
    flood_depth.reduceRegion({ reducer: ee.Reducer.max(), geometry: chennai, scale: 90, maxPixels: 1e13 }));

  print(c.name + ' — FwDET depth p95 / p99 (m):',
    flood_depth.reduceRegion({
      reducer: ee.Reducer.percentile([95, 99]), geometry: chennai, scale: 90, maxPixels: 1e13
    }));

  print(c.name + ' — pixels with WSE assigned (vs SAR flooded pixels above) — ' +
        'this count now also travels downstream as the wse_assigned band:',
    fw.wse.reduceRegion({ reducer: ee.Reducer.count(), geometry: chennai, scale: 90, maxPixels: 1e13 }));

  print(c.name + ' — usable boundary anchor pixels after slope+DEM filter:',
    fw.boundary.selfMask().reduceRegion({ reducer: ee.Reducer.count(), geometry: chennai, scale: 90, maxPixels: 1e13 }));

  // Depth-vs-slope correlation — kept as a standing diagnostic,
  // not tied to a specific expected value anymore. Testing showed
  // this sits around 0.4-0.47 regardless of the boundary slope
  // threshold (see header note #2) — it reflects a bias in the
  // inward-fill approximation itself, not the anchor selection.
  // Reported for transparency / to catch future regressions, not
  // as a pass/fail check.
  var corrInput = ee.Image.cat([
    flood_depth.rename('depth'),
    slope_pct.rename('slope')
  ]);
  print(c.name + ' — depth vs slope correlation (reference only, see header note #2):',
    corrInput.reduceRegion({
      reducer: ee.Reducer.pearsonsCorrelation(),
      geometry: chennai, scale: 90, maxPixels: 1e13
    }));

  // Cells excluded by the DEM-validity mask, for transparency
  print(c.name + ' — pixels excluded by DEM-zero artifact mask:',
    dem_valid.not().selfMask().reduceRegion({
      reducer: ee.Reducer.count(), geometry: chennai, scale: 90, maxPixels: 1e13
    }));

  // ═══ CONTEXT COVARIATES (unchanged) ═══════════════════════
  var P_total = ee.ImageCollection('NASA/GPM_L3/IMERG_V06')
    .filterDate(c.gpm_start, c.gpm_end)
    .filterBounds(chennai)
    .select('precipitationCal')
    .sum().clip(chennai).rename('rainfall_mm');

  var CN    = ee.Image(c.CN_base);
  var S_scs = ee.Image(25400).divide(CN).subtract(254);
  var P_minus_Ia = P_total.subtract(S_scs.multiply(0.2)).max(0);
  var Pe = P_minus_Ia.pow(2)
             .divide(P_minus_Ia.add(S_scs).max(0.001))
             .rename('effective_rain_mm');

  var C_runoff = ee.Image(1).subtract(
                   S_scs.divide(P_total.add(S_scs).max(0.001))
                 ).clamp(0.1, 0.95).rename('runoff_coeff');

  // ═══ VISUALIZATION ═════════════════════════════════════════
  Map.addLayer(sar_mask.selfMask(),
    { palette: ['#e31a1c'], opacity: 0.4 },
    '🔴 ' + c.name + ' SAR Extent (authoritative)', true);

  Map.addLayer(fw.boundary.selfMask(),
    { palette: ['#ffff00'] },
    '🟡 ' + c.name + ' FwDET boundary anchors', false);

  Map.addLayer(dem_valid.not().selfMask(),
    { palette: ['#ff00ff'] },
    '🟣 ' + c.name + ' DEM-zero artifact cells (excluded)', false);

  Map.addLayer(flood_depth,
    { min: 0, max: c.documented_max_depth_m,
      palette: ['#ffffcc','#a1dab4','#41b6c4','#225ea8','#0c2c84'] },
    '🌊 ' + c.name + ' FwDET Depth (m)', false);

  // ═══ EXPORTS (unchanged) ═══════════════════════════════════
  Export.image.toDrive({
    image:          sar_mask,
    description:    'SAR_FloodExtent_' + c.name,
    folder:         EXPORT_FOLDER,
    fileNamePrefix: 'Chennai_SAR_FloodExtent_' + c.name,
    region: chennai, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
  });

  Export.image.toDrive({
    image:          flood_depth.unmask(0).toFloat(),
    description:    'FloodDepth_FwDET_' + c.name,
    folder:         EXPORT_FOLDER,
    fileNamePrefix: 'Chennai_FloodDepth_FwDET_' + c.name,
    region: chennai, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
  });

  Export.image.toDrive({
    image: ee.Image.cat([
      sar_mask.rename('sar_flood_binary'),
      P_total.rename('rainfall_mm'),
      Pe.rename('effective_rain_mm'),
      C_runoff.rename('runoff_coeff'),
      hand.rename('hand_m'),
      slope_deg.rename('slope_deg'),
      dem.unmask(0).rename('elevation_m'),
      CN.rename('curve_number'),
      flood_depth.unmask(0).rename('flood_depth_m'),
      wse_assigned.unmask(0).rename('wse_assigned')
    ]).unmask(0).toFloat(),
    description:    'GNN_Features_' + c.name,
    folder:         EXPORT_FOLDER,
    fileNamePrefix: 'Chennai_GNN_' + c.name,
    region: chennai, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
  });

});


// ─────────────────────────────────────────────────────────────
// 7. BASE LAYERS
// ─────────────────────────────────────────────────────────────
Map.addLayer(dem, { min: 0, max: 30, palette: ['#006837','#ffffbf','#d73027'] },
  '🗻 DEM (' + DEM_SOURCE + ', zero-artifact masked)', false);
Map.addLayer(slope_pct, { min: 0, max: 5, palette: ['white','orange','red'] },
  '📐 Slope (%)', false);


// ─────────────────────────────────────────────────────────────
// SUMMARY
// ─────────────────────────────────────────────────────────────
print('══════════════════════════════════════════════════');
print('SAR + FwDET DEPTH v4 — fixes vs v2:');
print('  1. DEM-zero artifact cells (elevation_m exactly 0.0,');
print('     confirmed as the source of the 9m+ depths in the');
print('     Mandous export) excluded BEFORE depth calculation,');
print('     not clamped after. KEPT — verified working.');
print('  2. Boundary slope threshold: tested 0.2% vs 0.5% like-for-');
print('     like, tightening cost 17% coverage + inflated depths');
print('     for a modest correlation gain. REVERTED to 0.5%.');
print('  The ~0.4 depth/slope correlation is a fill-mechanism bias,');
print('  not fixable via anchor threshold — see header note #2.');
print('  Still no cap on depth — inspect max/p95/p99 per cyclone');
print('  rather than trusting a hidden ceiling.');
print('══════════════════════════════════════════════════');
