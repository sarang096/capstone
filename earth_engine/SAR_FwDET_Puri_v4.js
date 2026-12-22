// ============================================================
//  SAR EXTENT + FwDET DEPTH  —  v4 (Puri)
//  Cyclones : Titli (2018), Fani (2019), Yaas (2021), Dana (2024)
//  Region   : Puri, Odisha, India
//
//  Ported directly from the Chennai v4 script you're running.
//  FwDET mechanics, DEM-zero mask, boundary/fill parameters are
//  UNCHANGED — only AOI, cyclone catalogue, GPM version/band, and
//  one added export band differ. See notes below.
//
//  ⚠️ KNOWN GAP — READ BEFORE TRUSTING THE OUTPUT CSV:
//  Your downstream build_graph_dataset_puri.py expects
//  Q_peak_m3s, Tp_hr, and is_flat_terrain in the feature stack
//  (its docstring calls this the "v3 GEE stack" and says
//  runoff_coeff was dropped in favor of Tp_hr). THIS SCRIPT DOES
//  NOT COMPUTE THOSE — it still uses the same SCS-CN +
//  runoff_coeff approach as the Chennai v4 script you pasted,
//  because that's the only hydrology logic you've shown me. If
//  you have a separate script/notebook that derives Q_peak_m3s /
//  Tp_hr / is_flat_terrain, send it and I'll fold it in here.
//  Until then, NUMERIC_FEATURES in build_graph_dataset_puri.py
//  will silently fail to find those columns (they'll be treated
//  as all-NaN -> median-filled -> zero information), which is
//  exactly the "starved of features" failure mode prerequisite
//  (A) in that script warns about, just from a different cause.
//
//  CARRIED OVER FROM CHENNAI v4 (unchanged, do not re-tune here):
//
//  1. DEM-ZERO ARTIFACT MASK (kept)
//     On Chennai, 133 wet points had elevation_m == 0.0 exactly,
//     mean depth 7.59m (max 9.93m) vs 0.76m mean for elevation>0
//     points. Depth = WSE − DEM, so a DEM reading exactly 0 makes
//     depth equal the ENTIRE water surface elevation — a MERIT
//     nodata/coastal-fill artifact, masked out BEFORE boundary
//     extraction and depth calculation.
//     ⚠️ PURI-SPECIFIC: Puri is a coastal town with a beachfront
//     and low-lying sandy terrain right at sea level, so it is at
//     LEAST as exposed to this artifact as Chennai's harbor area —
//     arguably more so, since a larger fraction of this small AOI
//     sits near 0m. WATCH the 'pixels excluded by DEM-zero
//     artifact mask' diagnostic below. If it excludes a large
//     share of the AOI, that's a signal genuine near-sea-level
//     terrain is being dropped, not just nodata — consider
//     switching DEM_SOURCE to 'SRTM' and comparing.
//
//  2. BOUNDARY SLOPE THRESHOLD = 0.5%
//     Chennai testing compared 0.2% vs 0.5% like-for-like:
//     tightening to 0.2% cost 17% coverage and inflated depths
//     (median +29%) for a modest correlation gain. 0.5% retained
//     here too, but that comparison was run on Chennai terrain
//     and has NOT been re-validated for Puri. Puri is flatter and
//     much smaller, so the anchor population will differ — check
//     the 'usable boundary anchor pixels' diagnostic. If anchors
//     are sparse, the inward fill is averaging over long
//     distances and depths are unreliable regardless of threshold.
//
//     The residual ~0.4-0.47 depth/slope correlation on Chennai
//     is a bias in the iterative focal-mean fill itself (a cost-
//     distance-allocation approximation), not an anchor-selection
//     problem. Not fixable by parameter tuning here. The real fix
//     is official FwDET (QGIS/ArcGIS plugin, true nearest-boundary
//     cost allocation) on the exported SAR masks. Correlation is
//     printed below for reference only.
//
//  CHANGED FOR PURI:
//
//  3. GPM IMERG V06 → V07, band 'precipitationCal' → 'precipitation'
//     V06 does not extend to cover Oct-2024, so it returns ZERO
//     images for Dana. V07 covers the full record. V07 also
//     renamed the band: 'precipitationCal' does not exist in V07
//     (available bands: 'precipitation', 'precipitationUncal').
//     GPM is context-covariate only — it does NOT feed the FwDET
//     depth calculation, which is purely SAR + DEM.
//
//  4. documented_max_depth_m values are ESTIMATES for Puri.
//     No Puri-specific field survey was found for any of these
//     four events (Chennai's came from IMD/NDMA post-event
//     surveys). Used ONLY to set the visualization colour ramp
//     maximum — they do NOT clamp or constrain computed depth.
//     Inspect printed max/p95/p99 per cyclone instead of treating
//     these as validation targets.
//     ⚠️ Fani's flooding in Puri was driven largely by a ~1.5m
//     storm surge. FwDET infers depth from SAR extent + terrain;
//     surge-driven inundation IS captured in the extent, but the
//     boundary-anchor assumption (WSE interpolated inward from
//     flood edges) is built for fluvial/pluvial flooding and
//     behaves less predictably for a coastal surge with a
//     sustained seaward boundary. Treat Fani's depths with extra
//     caution.
//
//  5. NEW: wse_assigned band added to the GNN_Features export.
//     This is fw.wse.mask() — 1 where the inward fill actually
//     assigned a water-surface elevation, 0 where it never did.
//     Your build_graph_dataset_puri.py reads this automatically
//     if present, and uses it to tell genuine shallow flooding
//     apart from FwDET's unfilled pixels (which unmask(0) would
//     otherwise silently relabel as dry). Without this band, that
//     script has to mask out ALL sar==1 & depth==0 nodes from the
//     loss — on Chennai/Mandous that was 71% of SAR-flooded
//     points, i.e. most of the positives. This one band recovers
//     nearly all of that lost signal.
// ============================================================


// ─────────────────────────────────────────────────────────────
// 1. CONFIG
// ─────────────────────────────────────────────────────────────
var puri          = ee.Geometry.Rectangle([85.73, 19.72, 85.93, 19.92]);
var EXPORT_FOLDER = 'v1_puri';

var NDR_THRESHOLD = -0.25;
var HAND_LIMIT    = 10;
var FILTER_RADIUS = 30;

var DEM_SOURCE = 'MERIT';

// 0.5 retained from Chennai v4 — see header note #2. Not
// re-validated for Puri terrain; check anchor-count diagnostic.
var BOUNDARY_SLOPE_THRESHOLD_PCT = 0.5;

var BOUNDARY_SMOOTH_ITERATIONS = 10;
var FILL_ITERATIONS = 40;
var FILL_RADIUS_PX  = 2;
var MIN_DEPTH_M = 0.05;

Map.setCenter(85.83, 19.82, 12);   // rectangle midpoint — avoids the
                                     // Map.centerObject(geom, zoom)
                                     // client bug you hit earlier
Map.setOptions('HYBRID');


// ─────────────────────────────────────────────────────────────
// 2. STATIC LAYERS
// ─────────────────────────────────────────────────────────────
var merit = ee.Image('MERIT/Hydro/v1_0_1');

var dem = (DEM_SOURCE === 'MERIT')
  ? merit.select('elv').clip(puri).rename('elevation')
  : ee.Image('USGS/SRTMGL1_003').clip(puri).rename('elevation');

print('DEM source in use:', DEM_SOURCE);

// ── DEM validity mask ───────────────────────────────────────
// Excludes cells reading EXACTLY 0.0 — real terrain elevation
// essentially never lands on exact zero at float precision, so
// this is almost certainly nodata/coastal fill.
// CAVEAT (amplified for Puri): this is a heuristic, not a proper
// nodata-flag check. Puri sits directly on the Bay of Bengal with
// extensive near-sea-level sand and low coastal plain, so the
// risk of excluding GENUINE ground here is higher than it was for
// Chennai. The excluded-pixel count is printed below — if it's a
// large fraction of the AOI, investigate before trusting depth.
var dem_valid = dem.neq(0);
dem = dem.updateMask(dem_valid);

var slope_deg = ee.Terrain.slope(dem);
var slope_pct = slope_deg.multiply(Math.PI / 180).tan().multiply(100)
                  .rename('slope_pct');

var hand      = merit.select('hnd').clip(puri);
var hand_mask = hand.lt(HAND_LIMIT);

var jrc             = ee.Image('JRC/GSW1_4/GlobalSurfaceWater');
var permanent_water = jrc.select('seasonality').gte(10).unmask(0);
var not_permanent   = permanent_water.not();

var CELL_AREA_KM2 = 0.068;
var drainArea_km2 = ee.Image('WWF/HydroSHEDS/15ACC').clip(puri)
                      .multiply(CELL_AREA_KM2);

// One-off AOI-level diagnostic: how much of the AOI does the
// DEM-zero mask remove? Printed once, not per cyclone, since it
// is cyclone-independent.
print('AOI pixels excluded by DEM-zero artifact mask:',
  dem_valid.not().selfMask().reduceRegion({
    reducer: ee.Reducer.count(), geometry: puri, scale: 90, maxPixels: 1e13
  }));
print('AOI total pixels (for comparison):',
  ee.Image(1).clip(puri).reduceRegion({
    reducer: ee.Reducer.count(), geometry: puri, scale: 90, maxPixels: 1e13
  }));


// ─────────────────────────────────────────────────────────────
// 3. CYCLONE CATALOGUE
//    SAR windows confirmed against live console output for this
//    exact AOI (PRE/POST counts: Titli 5/5, Fani 5/6, Yaas 4/4,
//    Dana 4/4). GPM windows confirmed non-zero (144/192/144/144).
//    documented_max_depth_m are ESTIMATES — see header note #4.
// ─────────────────────────────────────────────────────────────
var cyclones = [
  {
    name: 'Titli',
    sar_pre_start: '2018-09-28', sar_pre_end: '2018-10-09',
    sar_post_start: '2018-10-11', sar_post_end: '2018-10-19',
    sar_note: '6-day revisit (S1A+S1B). Landfall ~300km south at Palasa, AP — indirect but documented urban flooding in Puri.',
    gpm_start: '2018-10-09', gpm_end: '2018-10-12',
    CN_base: 80,                    // AMC-III: Oct, tail of SW monsoon, soil moist
    documented_max_depth_m: 1.0     // ESTIMATE — viz ramp only, not a cap
  },
  {
    name: 'Fani',
    sar_pre_start: '2019-04-20', sar_pre_end: '2019-05-01',
    sar_post_start: '2019-05-03', sar_post_end: '2019-05-11',
    sar_note: '6-day revisit (S1A+S1B). Direct landfall at Puri — the clearest SAR flood signal expected.',
    gpm_start: '2019-05-01', gpm_end: '2019-05-05',
    CN_base: 68,                    // AMC-I/II: May, pre-monsoon, soil dry
    documented_max_depth_m: 1.5     // ESTIMATE — surge-influenced, see header note #4
  },
  {
    name: 'Yaas',
    sar_pre_start: '2021-05-12', sar_pre_end: '2021-05-24',
    sar_post_start: '2021-05-26', sar_post_end: '2021-06-03',
    sar_note: '6-day revisit (S1A+S1B). Landfall ~200km north near Balasore — Puri on the rain/surge fringe.',
    gpm_start: '2021-05-24', gpm_end: '2021-05-27',
    CN_base: 65,                    // AMC-I/II: May, pre-monsoon, soil dry
    documented_max_depth_m: 0.8     // ESTIMATE — weaker fringe event
  },
  {
    name: 'Dana',
    sar_pre_start: '2024-10-10', sar_pre_end: '2024-10-23',
    sar_post_start: '2024-10-25', sar_post_end: '2024-11-06',
    sar_note: '12-day revisit (S1A only, S1B dead since Dec-2021). Landfall ~150km north; Puri on southern edge of corridor. Verify returned pass dates below.',
    gpm_start: '2024-10-23', gpm_end: '2024-10-26',
    CN_base: 78,                    // AMC-III: Oct, tail of SW monsoon, soil moist
    documented_max_depth_m: 1.0     // ESTIMATE — viz ramp only, not a cap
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
    .filterBounds(puri)
    .filterDate(startDate, endDate)
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'))
    .select(['VV', 'VH']);
}


// ─────────────────────────────────────────────────────────────
// 5. FwDET DEPTH  (mechanics unchanged from Chennai v4)
//    Takes demValidMask and excludes invalid-DEM cells from
//    boundary extraction, the inward fill, AND the final depth.
// ─────────────────────────────────────────────────────────────
function fwdetDepth(floodBinary, demImg, slopePctImg, demValidMask) {

  var floodBool = floodBinary.eq(1).and(demValidMask);

  // ── 5.1  BOUNDARY EXTRACTION ──────────────────────────────
  var eroded   = floodBinary.focal_min({
    radius: 1, units: 'pixels', kernelType: 'square'
  });
  var boundary = floodBinary.and(eroded.not());

  // ── 5.2  BOUNDARY FILTERING (slope + DEM validity) ────────
  var boundaryFiltered = boundary
    .and(slopePctImg.lte(BOUNDARY_SLOPE_THRESHOLD_PCT))
    .and(demValidMask);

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

  var pre  = applySpeckleFilter(preCol.map(toLinear).mean().clip(puri));
  var post = applySpeckleFilter(postCol.map(toLinear).mean().clip(puri));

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
      reducer: ee.Reducer.sum(), geometry: puri, scale: 90, maxPixels: 1e13
    }));

  // ═══ FwDET DEPTH ═══════════════════════════════════════════
  var fw = fwdetDepth(sar_mask, dem, slope_pct, dem_valid);

  var flood_depth = fw.depth
    .where(permanent_water, 0)
    .updateMask(fw.depth.gte(MIN_DEPTH_M))
    .rename('flood_depth_m');

  // wse_assigned: 1 where the inward fill assigned a WSE value at
  // all, 0 where it never reached that pixel. This is what lets
  // build_graph_dataset_puri.py tell "genuinely dry" apart from
  // "SAR says flooded but FwDET never filled it" — see header #5.
  var wse_assigned = fw.wse.mask().rename('wse_assigned');

  // ═══ DIAGNOSTICS ═══════════════════════════════════════════
  print(c.name + ' — FwDET depth mean (m):',
    flood_depth.reduceRegion({ reducer: ee.Reducer.mean(), geometry: puri, scale: 90, maxPixels: 1e13 }));

  print(c.name + ' — FwDET depth MAX (m)  [est. max = ' +
        c.documented_max_depth_m + ' m, ESTIMATE ONLY — not a validation target]:',
    flood_depth.reduceRegion({ reducer: ee.Reducer.max(), geometry: puri, scale: 90, maxPixels: 1e13 }));

  print(c.name + ' — FwDET depth p95 / p99 (m):',
    flood_depth.reduceRegion({
      reducer: ee.Reducer.percentile([95, 99]), geometry: puri, scale: 90, maxPixels: 1e13
    }));

  print(c.name + ' — pixels with WSE assigned (vs SAR flooded pixels above):',
    fw.wse.reduceRegion({ reducer: ee.Reducer.count(), geometry: puri, scale: 90, maxPixels: 1e13 }));

  // CRITICAL for a small AOI like Puri: if this is very low, the
  // inward fill has too few anchors and interior WSE is being
  // averaged from distant boundary cells — depths become
  // unreliable. Compare against SAR flooded pixel count above.
  print(c.name + ' — usable boundary anchor pixels after slope+DEM filter:',
    fw.boundary.selfMask().reduceRegion({ reducer: ee.Reducer.count(), geometry: puri, scale: 90, maxPixels: 1e13 }));

  var corrInput = ee.Image.cat([
    flood_depth.rename('depth'),
    slope_pct.rename('slope')
  ]);
  print(c.name + ' — depth vs slope correlation (reference only, see header note #2):',
    corrInput.reduceRegion({
      reducer: ee.Reducer.pearsonsCorrelation(),
      geometry: puri, scale: 90, maxPixels: 1e13
    }));

  // ═══ CONTEXT COVARIATES ════════════════════════════════════
  // GPM IMERG V07 (NOT V06 — no Oct-2024 coverage) and band
  // 'precipitation' (NOT 'precipitationCal' — renamed in V07).
  var gpmCol = ee.ImageCollection('NASA/GPM_L3/IMERG_V07')
    .filterDate(c.gpm_start, c.gpm_end)
    .filterBounds(puri)
    .select('precipitation');

  var gpmCount = gpmCol.size().getInfo();
  print(c.name + ' GPM IMERG image count:', gpmCount);

  var P_total, Pe, C_runoff;
  if (gpmCount === 0) {
    print('⚠️  ' + c.name + ' — GPM returned 0 images for ' + c.gpm_start +
          ' → ' + c.gpm_end + '. Rainfall covariates will export as zeros. ' +
          'FwDET depth is UNAFFECTED (it does not use rainfall).');
    P_total  = ee.Image(0).clip(puri).rename('rainfall_mm');
    Pe       = ee.Image(0).clip(puri).rename('effective_rain_mm');
    C_runoff = ee.Image(0).clip(puri).rename('runoff_coeff');
  } else {
    P_total = gpmCol.sum().clip(puri).rename('rainfall_mm');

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
      P_total.reduceRegion({ reducer: ee.Reducer.mean(), geometry: puri, scale: 90, maxPixels: 1e13 }));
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
    fileNamePrefix: 'Puri_SAR_FloodExtent_' + c.name,
    region: puri, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
  });

  Export.image.toDrive({
    image:          flood_depth.unmask(0).toFloat(),
    description:    'FloodDepth_FwDET_' + c.name,
    folder:         EXPORT_FOLDER,
    fileNamePrefix: 'Puri_FloodDepth_FwDET_' + c.name,
    region: puri, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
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
      wse_assigned.unmask(0).rename('wse_assigned')   // NEW — see header #5
    ]).unmask(0).toFloat(),
    description:    'GNN_Features_' + c.name,
    folder:         EXPORT_FOLDER,
    fileNamePrefix: 'Puri_GNN_' + c.name,
    region: puri, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
  });

});


// ─────────────────────────────────────────────────────────────
// 7. BASE LAYERS
// ─────────────────────────────────────────────────────────────
Map.addLayer(dem, { min: 0, max: 30, palette: ['#006837','#ffffbf','#d73027'] },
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
print('SAR + FwDET DEPTH v4 — PURI');
print('  Extent →  Sentinel-1 SAR NDR change detection');
print('  Depth  →  FwDET (boundary anchors + inward WSE fill),');
print('            SAR+DEM only — rainfall is NOT used for depth.');
print('  Dataset fixes vs the Chennai script:');
print('    1. GPM IMERG V06 → V07 (V06 has no Oct-2024 coverage)');
print('    2. band precipitationCal → precipitation (renamed in V07)');
print('    3. Added wse_assigned band to GNN_Features export —');
print('       lets the downstream fold-builder tell genuine');
print('       shallow flooding apart from FwDET unfilled pixels.');
print('  ⚠️ STILL MISSING vs what build_graph_dataset_puri.py');
print('     expects: Q_peak_m3s, Tp_hr, is_flat_terrain. This');
print('     script still exports runoff_coeff + elevation_m (the');
print('     Chennai v4 approach). Provide the hydrology script');
print('     that derives those three if you need them.');
print('  CHECK THESE BEFORE TRUSTING DEPTHS:');
print('    1. DEM-zero excluded pixels vs AOI total (printed above)');
print('       — Puri is coastal, higher risk of dropping real ground.');
print('    2. Boundary anchor count vs SAR flooded pixels per cyclone');
print('       — small AOI + flat terrain may leave too few anchors.');
print('    3. depth max/p95/p99 — there is deliberately NO depth cap.');
print('  documented_max_depth_m are ESTIMATES (no Puri field survey');
print('  found); they set the colour ramp only and validate nothing.');
print('══════════════════════════════════════════════════');
