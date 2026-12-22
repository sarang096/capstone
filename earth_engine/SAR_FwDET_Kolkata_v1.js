/Cyclone Flood Risk & Evacuation Routing System | Python, Google Earth Engine
(In Progress)
• Built an end-to-end ML pipeline to predict road-level flood risk during cyclones using Sentinel-1 satellite
imagery, OpenStreetMap, and weather data from 15 city-events across 4 Indian cities (3.1M sample points).
• Trained a HistGBM classifier on 30 geospatial features per road segment, outperforming a GraphSAGE GNN
baseline in 14 of 15 held-out-event folds.
• Designed a masked-label experiment with contiguous block masking to test whether flood labels could be
recovered for the 60–80% of road segments a satellite pass never observes
// ─────────────────────────────────────────────────────────────
// 1. CONFIG
// ─────────────────────────────────────────────────────────────
// Covers central Kolkata, southern suburbs (Behala etc.), and
// NSCBI airport (22.6547N, 88.4467E) near the NE corner.
var kolkata        = ee.Geometry.Rectangle([88.25, 22.42, 88.50, 22.70]);
var EXPORT_FOLDER  = 'v1_kolkata';

var NDR_THRESHOLD = -0.25;
var HAND_LIMIT    = 10;
var FILTER_RADIUS = 30;

var DEM_SOURCE = 'MERIT';

// 0.5 retained from Chennai/Puri v4 — see header note #2. Not
// re-validated for Kolkata terrain; check anchor-count diagnostic.
var BOUNDARY_SLOPE_THRESHOLD_PCT = 0.5;

var BOUNDARY_SMOOTH_ITERATIONS = 10;
var FILL_ITERATIONS = 40;
var FILL_RADIUS_PX  = 2;
var MIN_DEPTH_M = 0.05;

Map.setCenter(88.375, 22.56, 11);   // rectangle midpoint
Map.setOptions('HYBRID');


// ─────────────────────────────────────────────────────────────
// 2. STATIC LAYERS
// ─────────────────────────────────────────────────────────────
var merit = ee.Image('MERIT/Hydro/v1_0_1');

var dem = (DEM_SOURCE === 'MERIT')
  ? merit.select('elv').clip(kolkata).rename('elevation')
  : ee.Image('USGS/SRTMGL1_003').clip(kolkata).rename('elevation');

print('DEM source in use:', DEM_SOURCE);

// ── DEM validity mask ───────────────────────────────────────
// Excludes cells reading EXACTLY 0.0 — see header note #1.
var dem_valid = dem.neq(0);
dem = dem.updateMask(dem_valid);

var slope_deg = ee.Terrain.slope(dem);
var slope_pct = slope_deg.multiply(Math.PI / 180).tan().multiply(100)
                  .rename('slope_pct');

var hand      = merit.select('hnd').clip(kolkata);
var hand_mask = hand.lt(HAND_LIMIT);

var jrc             = ee.Image('JRC/GSW1_4/GlobalSurfaceWater');
var permanent_water = jrc.select('seasonality').gte(10).unmask(0);
var not_permanent   = permanent_water.not();

var CELL_AREA_KM2 = 0.068;
var drainArea_km2 = ee.Image('WWF/HydroSHEDS/15ACC').clip(kolkata)
                      .multiply(CELL_AREA_KM2);

print('AOI pixels excluded by DEM-zero artifact mask:',
  dem_valid.not().selfMask().reduceRegion({
    reducer: ee.Reducer.count(), geometry: kolkata, scale: 90, maxPixels: 1e13
  }));
print('AOI total pixels (for comparison):',
  ee.Image(1).clip(kolkata).reduceRegion({
    reducer: ee.Reducer.count(), geometry: kolkata, scale: 90, maxPixels: 1e13
  }));


// ─────────────────────────────────────────────────────────────
// 3. CYCLONE CATALOGUE
//    SAR/GPM windows are BEST-EFFORT based on revisit cadence and
//    landfall date. UNLIKE the Puri catalogue, these have NOT been
//    confirmed against live console output for this exact AOI yet
//    — run this script and check the PRE/POST image counts and
//    dates printed below before trusting the results. Widen a
//    window if it returns 0 images.
// ─────────────────────────────────────────────────────────────
var cyclones = [
  {
    name: 'Amphan',
    sar_pre_start: '2020-05-08', sar_pre_end: '2020-05-19',
    sar_post_start: '2020-05-21', sar_post_end: '2020-05-29',
    sar_note: '6-day revisit (S1A+S1B). Direct landfall near Bakkhali, ~20 May 2020 — fiercest cyclone to hit West Bengal in a century, flooded Kolkata airport.',
    gpm_start: '2020-05-19', gpm_end: '2020-05-23',
    CN_base: 68,                    // AMC-I/II: May, pre-monsoon, soil dry
    documented_max_depth_m: 2.0     // ESTIMATE — severe direct hit, viz ramp only
  },
  {
    name: 'Bulbul',
    sar_pre_start: '2019-10-28', sar_pre_end: '2019-11-08',
    sar_post_start: '2019-11-10', sar_post_end: '2019-11-18',
    sar_note: '6-day revisit (S1A+S1B). Landfall near Sagar Island, 9-10 Nov 2019 — NOT purely fringe: Kolkata recorded ~72mm rain/12hr, trees fell blocking city roads. See header note #6.',
    gpm_start: '2019-11-08', gpm_end: '2019-11-12',
    CN_base: 75,                    // AMC-II/III: Nov, some residual post-monsoon moisture
    documented_max_depth_m: 0.8     // ESTIMATE — moderate impact, not minimal
  },
  {
    name: 'Yaas',
    sar_pre_start: '2021-05-12', sar_pre_end: '2021-05-24',
    sar_post_start: '2021-05-26', sar_post_end: '2021-06-03',
    sar_note: '6-day revisit (S1A+S1B). Landfall near Balasore, Odisha, 26 May 2021 — ~200km SW of Kolkata, genuine fringe case here.',
    gpm_start: '2021-05-24', gpm_end: '2021-05-27',
    CN_base: 65,                    // AMC-I/II: May, pre-monsoon, soil dry
    documented_max_depth_m: 0.5     // ESTIMATE — weakest fringe event for this city
  },
  {
    name: 'Remal',
    sar_pre_start: '2024-05-10', sar_pre_end: '2024-05-23',
    sar_post_start: '2024-05-25', sar_post_end: '2024-06-06',
    sar_note: '12-day revisit (S1A only, S1B dead since Dec-2021). Landfall between Sagar Island and Khepupara, night of 26-27 May 2024 — documented Kolkata waterlogging, downed trees. Verify returned pass dates below.',
    gpm_start: '2024-05-25', gpm_end: '2024-05-29',
    CN_base: 68,                    // AMC-I/II: May, pre-monsoon, soil dry
    documented_max_depth_m: 1.0     // ESTIMATE — direct-ish but weaker than Amphan
  }
];


// ─────────────────────────────────────────────────────────────
// 4. SAR HELPERS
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
    .filterBounds(kolkata)
    .filterDate(startDate, endDate)
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'))
    .select(['VV', 'VH']);
}


// ─────────────────────────────────────────────────────────────
// 5. FwDET DEPTH  (mechanics unchanged from Chennai/Puri v4)
// ─────────────────────────────────────────────────────────────
function fwdetDepth(floodBinary, demImg, slopePctImg, demValidMask) {

  var floodBool = floodBinary.eq(1).and(demValidMask);

  var eroded   = floodBinary.focal_min({
    radius: 1, units: 'pixels', kernelType: 'square'
  });
  var boundary = floodBinary.and(eroded.not());

  var boundaryFiltered = boundary
    .and(slopePctImg.lte(BOUNDARY_SLOPE_THRESHOLD_PCT))
    .and(demValidMask);

  var bElev = demImg.updateMask(boundaryFiltered);

  var bSmooth = bElev.focal_mean({
    radius:     1,
    units:      'pixels',
    kernelType: 'square',
    iterations: BOUNDARY_SMOOTH_ITERATIONS
  }).updateMask(boundaryFiltered);

  var wse = bSmooth;
  for (var i = 0; i < FILL_ITERATIONS; i++) {
    var expanded = wse.focal_mean({
      radius: FILL_RADIUS_PX, units: 'pixels', kernelType: 'square'
    });
    wse = wse.unmask(expanded).updateMask(floodBool);
  }
  wse = wse.rename('wse_m');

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
    print('⚠️  SKIPPING ' + c.name + ' — SAR window has 0 images. ' +
          'Widen sar_pre_start/end or sar_post_start/end for this cyclone.');
    return;
  }

  var pre  = applySpeckleFilter(preCol.map(toLinear).mean().clip(kolkata));
  var post = applySpeckleFilter(postCol.map(toLinear).mean().clip(kolkata));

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
      reducer: ee.Reducer.sum(), geometry: kolkata, scale: 90, maxPixels: 1e13
    }));

  // ═══ FwDET DEPTH ═══════════════════════════════════════════
  var fw = fwdetDepth(sar_mask, dem, slope_pct, dem_valid);

  var flood_depth = fw.depth
    .where(permanent_water, 0)
    .updateMask(fw.depth.gte(MIN_DEPTH_M))
    .rename('flood_depth_m');

  var wse_assigned = fw.wse.mask().rename('wse_assigned');

  // ═══ DIAGNOSTICS ═══════════════════════════════════════════
  print(c.name + ' — FwDET depth mean (m):',
    flood_depth.reduceRegion({ reducer: ee.Reducer.mean(), geometry: kolkata, scale: 90, maxPixels: 1e13 }));

  print(c.name + ' — FwDET depth MAX (m)  [est. max = ' +
        c.documented_max_depth_m + ' m, ESTIMATE ONLY — not a validation target]:',
    flood_depth.reduceRegion({ reducer: ee.Reducer.max(), geometry: kolkata, scale: 90, maxPixels: 1e13 }));

  print(c.name + ' — FwDET depth p95 / p99 (m):',
    flood_depth.reduceRegion({
      reducer: ee.Reducer.percentile([95, 99]), geometry: kolkata, scale: 90, maxPixels: 1e13
    }));

  print(c.name + ' — pixels with WSE assigned (vs SAR flooded pixels above):',
    fw.wse.reduceRegion({ reducer: ee.Reducer.count(), geometry: kolkata, scale: 90, maxPixels: 1e13 }));

  print(c.name + ' — usable boundary anchor pixels after slope+DEM filter:',
    fw.boundary.selfMask().reduceRegion({ reducer: ee.Reducer.count(), geometry: kolkata, scale: 90, maxPixels: 1e13 }));

  var corrInput = ee.Image.cat([
    flood_depth.rename('depth'),
    slope_pct.rename('slope')
  ]);
  print(c.name + ' — depth vs slope correlation (reference only, see header note #2):',
    corrInput.reduceRegion({
      reducer: ee.Reducer.pearsonsCorrelation(),
      geometry: kolkata, scale: 90, maxPixels: 1e13
    }));

  // ═══ CONTEXT COVARIATES ════════════════════════════════════
  // GPM IMERG V07 (covers the full record, including recent
  // events like Remal) and band 'precipitation' (V07 renamed it
  // from 'precipitationCal').
  var gpmCol = ee.ImageCollection('NASA/GPM_L3/IMERG_V07')
    .filterDate(c.gpm_start, c.gpm_end)
    .filterBounds(kolkata)
    .select('precipitation');

  var gpmCount = gpmCol.size().getInfo();
  print(c.name + ' GPM IMERG image count:', gpmCount);

  var P_total, Pe, C_runoff;
  if (gpmCount === 0) {
    print('⚠️  ' + c.name + ' — GPM returned 0 images for ' + c.gpm_start +
          ' → ' + c.gpm_end + '. Rainfall covariates will export as zeros. ' +
          'FwDET depth is UNAFFECTED (it does not use rainfall).');
    P_total  = ee.Image(0).clip(kolkata).rename('rainfall_mm');
    Pe       = ee.Image(0).clip(kolkata).rename('effective_rain_mm');
    C_runoff = ee.Image(0).clip(kolkata).rename('runoff_coeff');
  } else {
    P_total = gpmCol.sum().clip(kolkata).rename('rainfall_mm');

    var CN    = ee.Image(c.CN_base);
    var S_scs = ee.Image(25400).divide(CN).subtract(254);
    var P_minus_Ia = P_total.subtract(S_scs.multiply(0.2)).max(0);
    Pe = P_minus_Ia.pow(2)
           .divide(P_minus_Ia.add(S_scs).max(0.001))
           .rename('effective_rain_mm');

    C_runoff = ee.Image(1).subtract(
                 S_scs.divide(P_total.add(S_scs).max(0.001))
               ).clamp(0.1, 0.95).rename('runoff_coeff');

    print(c.name + ' — total rainfall (mm) mean:',
      P_total.reduceRegion({ reducer: ee.Reducer.mean(), geometry: kolkata, scale: 90, maxPixels: 1e13 }));
  }

  // ═══ VISUALIZATION ═════════════════════════════════════════
  Map.addLayer(sar_mask.selfMask(),
    { palette: ['#e31a1c'], opacity: 0.4 },
    '🔴 ' + c.name + ' SAR Extent (authoritative)', true);

  Map.addLayer(fw.boundary.selfMask(),
    { palette: ['#ffff00'] },
    '🟡 ' + c.name + ' FwDET boundary anchors', false);

  Map.addLayer(flood_depth,
    { min: 0, max: c.documented_max_depth_m,
      palette: ['#ffffcc','#a1dab4','#41b6c4','#225ea8','#0c2c84'] },
    '🌊 ' + c.name + ' FwDET Depth (m)', false);

  // ═══ EXPORTS ═══════════════════════════════════════════════
  Export.image.toDrive({
    image:          sar_mask,
    description:    'SAR_FloodExtent_' + c.name,
    folder:         EXPORT_FOLDER,
    fileNamePrefix: 'Kolkata_SAR_FloodExtent_' + c.name,
    region: kolkata, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
  });

  Export.image.toDrive({
    image:          flood_depth.unmask(0).toFloat(),
    description:    'FloodDepth_FwDET_' + c.name,
    folder:         EXPORT_FOLDER,
    fileNamePrefix: 'Kolkata_FloodDepth_FwDET_' + c.name,
    region: kolkata, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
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
      ee.Image(c.CN_base).rename('curve_number'),
      flood_depth.unmask(0).rename('flood_depth_m'),
      wse_assigned.unmask(0).rename('wse_assigned')
    ]).unmask(0).toFloat(),
    description:    'GNN_Features_' + c.name,
    folder:         EXPORT_FOLDER,
    fileNamePrefix: 'Kolkata_GNN_' + c.name,
    region: kolkata, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
  });

});


// ─────────────────────────────────────────────────────────────
// 7. BASE LAYERS
// ─────────────────────────────────────────────────────────────
Map.addLayer(dem, { min: 0, max: 15, palette: ['#006837','#ffffbf','#d73027'] },
  '🗻 DEM (' + DEM_SOURCE + ', zero-artifact masked)', false);
Map.addLayer(slope_pct, { min: 0, max: 5, palette: ['white','orange','red'] },
  '📐 Slope (%)', false);
Map.addLayer(dem_valid.not().selfMask(), { palette: ['#ff00ff'] },
  '🟣 DEM-zero artifact cells (excluded, AOI-wide)', false);
Map.addLayer(hand, { min: 0, max: 20,
  palette: ['#001533','#023858','#0570b0','#74a9cf','#f7f7f7'] },
  '🏔 HAND (m above drainage)', false);


// ─────────────────────────────────────────────────────────────
// SUMMARY
// ─────────────────────────────────────────────────────────────
print('══════════════════════════════════════════════════');
print('SAR + FwDET DEPTH v1 — KOLKATA');
print('  Extent →  Sentinel-1 SAR NDR change detection');
print('  Depth  →  FwDET (boundary anchors + inward WSE fill),');
print('            SAR+DEM only — rainfall is NOT used for depth.');
print('  4 cyclones: Amphan (direct, severe), Remal (direct-ish),');
print('  Bulbul (moderate — NOT purely fringe, see note #6), Yaas');
print('  (genuine fringe, ~200km landfall distance).');
print('  ⚠️ SAR/GPM windows are BEST-EFFORT, unlike the Puri');
print('     catalogue which was confirmed against live output.');
print('     CHECK the PRE/POST image counts printed above for');
print('     every cyclone before trusting anything downstream.');
print('  CHECK THESE BEFORE TRUSTING DEPTHS:');
print('    1. DEM-zero excluded pixels vs AOI total — Kolkata is');
print('       low-lying deltaic terrain, same risk as Puri.');
print('    2. Boundary anchor count vs SAR flooded pixels per');
print('       cyclone — flat terrain may leave too few anchors.');
print('    3. depth max/p95/p99 — there is deliberately NO depth cap.');
print('  documented_max_depth_m are ESTIMATES (no Kolkata field');
print('  survey found); they set the colour ramp only.');
print('══════════════════════════════════════════════════');
