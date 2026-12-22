// ============================================================
//  SAR EXTENT + FwDET DEPTH  —  v1 (Porbandar)
//  Cyclones : Vayu (2019), Tauktae (2021), Biparjoy (2023)
//  Region   : Porbandar, Gujarat, India (Arabian Sea coast)
//
//  Ported from the Kolkata v1 / Puri v4 lineage. Same FwDET
//  mechanics, DEM-zero mask, boundary/fill parameters. Everything
//  learned on Puri/Kolkata folded in from the start.
//
//  ⚠️ WHY ONLY 3 CYCLONES, NOT 4:
//  Unlike the Bay of Bengal cities (Puri: 4, Kolkata: 4), Gujarat's
//  Arabian Sea coast genuinely only has 3 well-documented, non-
//  overlapping cyclone events with usable Sentinel-1 coverage in
//  the modern era. This is a real ceiling, not a shortcut -- do
//  not pad this catalogue with a 4th weaker event just to match
//  the other cities' fold count. Say so plainly in the writeup.
//
//  ⚠️ WHY THIS CITY MATTERS DESPITE FEWER EVENTS:
//  Puri, Kolkata (and Chennai, if you fix its Michaung gap) are
//  ALL Bay of Bengal cities -- different storms hitting different
//  cities, but the same ocean basin, same general season (Apr-Dec),
//  same monsoon regime. Porbandar is Arabian Sea, different season
//  (May-Jun, pre-southwest-monsoon), different climatology, and
//  none of these 3 storms overlaps with anything used for the
//  other cities. For a paper claiming the model generalizes beyond
//  one basin, this city is worth more evidentially than a 4th Bay
//  of Bengal city would have been, even with one fewer event.
//
//  CARRIED OVER FROM PURI/KOLKATA (unchanged, do not re-tune here):
//
//  1. DEM-ZERO ARTIFACT MASK (kept)
//     Same MERIT nodata/coastal-fill artifact as before. Porbandar
//     is a coastal port city with low-lying areas near the
//     harbor -- watch the 'pixels excluded' diagnostic same as the
//     other cities.
//
//  2. BOUNDARY SLOPE THRESHOLD = 0.5%
//     Retained, NOT re-validated for Porbandar/Saurashtra terrain,
//     which is drier and has more relief nearby than the deltaic
//     flatness of Puri/Kolkata. Check the anchor-count diagnostic
//     -- this terrain may behave differently from the Bay of
//     Bengal cities in ways the other two didn't reveal.
//
//  3. wse_assigned + GPM V07 included from day one (learned from
//     Puri/Kolkata, not applied as a follow-up patch here).
//
//  CYCLONE-SPECIFIC NOTES (dates verified against IMD/news sources
//  as of Aug 2026):
//
//  4. VAYU (13 Jun 2019) — NEAR-MISS, no landfall. Closest approach
//     to the Saurashtra coast (~50km offshore) around 13 Jun 2019.
//     Recurved out to sea before landfall. Damage was wind/wave-
//     driven (damaged a temple near Porbandar, ~40-45 fishing boats
//     lost in Veraval/Porbandar), NOT primarily inundation-driven.
//     Expect this to be the driest fold by a wide margin -- if SAR
//     shows meaningful flood extent here, treat it with suspicion
//     (could be wave/spray effects on NDR rather than true flooding).
//     S1A+S1B active, 6-day revisit.
//
//  5. TAUKTAE (17-18 May 2021) — DIRECT. IMD's own landfall
//     description places it "between Porbandar and Mahuva" --
//     Porbandar is essentially the landfall reference point. Most
//     severe cyclone to hit Gujarat in ~20 years per state
//     officials. S1A+S1B active, 6-day revisit.
//
//  6. BIPARJOY (15 Jun 2023) — MODERATE, not direct. Landfall was
//     ~150km north at Jakhau, Kutch, but over 3,000 people were
//     evacuated from 31 villages in Porbandar district ahead of
//     it, confirming real (if not epicentral) local impact. S1A
//     only (S1B dead since Dec 2021), 12-day revisit -- WIDER SAR
//     windows below, verify returned pass dates.
//
//  7. documented_max_depth_m values are ESTIMATES — no Porbandar-
//     specific field survey was found for any of these three
//     events. Used ONLY for the visualization colour ramp maximum.
//     Arabian Sea cyclones here were comparatively less surge-
//     dominant at Porbandar than at their actual landfall points
//     (Tauktae's worst surge was Junagarh/Diu, not Porbandar
//     itself), so depths at this AOI may be modest even for the
//     "direct" fold -- inspect printed max/p95/p99, don't assume.
// ============================================================


// ─────────────────────────────────────────────────────────────
// 1. CONFIG
// ─────────────────────────────────────────────────────────────
var porbandar      = ee.Geometry.Rectangle([69.55, 21.58, 69.72, 21.72]);
var EXPORT_FOLDER  = 'v1_porbandar';

var NDR_THRESHOLD = -0.25;
var HAND_LIMIT    = 10;
var FILTER_RADIUS = 30;

var DEM_SOURCE = 'MERIT';

// 0.5 retained from Chennai/Puri/Kolkata v4/v1 -- see header note
// #2. NOT re-validated for Saurashtra terrain.
var BOUNDARY_SLOPE_THRESHOLD_PCT = 0.5;

var BOUNDARY_SMOOTH_ITERATIONS = 10;
var FILL_ITERATIONS = 40;
var FILL_RADIUS_PX  = 2;
var MIN_DEPTH_M = 0.05;

Map.setCenter(69.635, 21.65, 12);   // rectangle midpoint
Map.setOptions('HYBRID');


// ─────────────────────────────────────────────────────────────
// 2. STATIC LAYERS
// ─────────────────────────────────────────────────────────────
var merit = ee.Image('MERIT/Hydro/v1_0_1');

var dem = (DEM_SOURCE === 'MERIT')
  ? merit.select('elv').clip(porbandar).rename('elevation')
  : ee.Image('USGS/SRTMGL1_003').clip(porbandar).rename('elevation');

print('DEM source in use:', DEM_SOURCE);

var dem_valid = dem.neq(0);
dem = dem.updateMask(dem_valid);

var slope_deg = ee.Terrain.slope(dem);
var slope_pct = slope_deg.multiply(Math.PI / 180).tan().multiply(100)
                  .rename('slope_pct');

var hand      = merit.select('hnd').clip(porbandar);
var hand_mask = hand.lt(HAND_LIMIT);

var jrc             = ee.Image('JRC/GSW1_4/GlobalSurfaceWater');
var permanent_water = jrc.select('seasonality').gte(10).unmask(0);
var not_permanent   = permanent_water.not();

var CELL_AREA_KM2 = 0.068;
var drainArea_km2 = ee.Image('WWF/HydroSHEDS/15ACC').clip(porbandar)
                      .multiply(CELL_AREA_KM2);

print('AOI pixels excluded by DEM-zero artifact mask:',
  dem_valid.not().selfMask().reduceRegion({
    reducer: ee.Reducer.count(), geometry: porbandar, scale: 90, maxPixels: 1e13
  }));
print('AOI total pixels (for comparison):',
  ee.Image(1).clip(porbandar).reduceRegion({
    reducer: ee.Reducer.count(), geometry: porbandar, scale: 90, maxPixels: 1e13
  }));


// ─────────────────────────────────────────────────────────────
// 3. CYCLONE CATALOGUE
//    SAR/GPM windows are BEST-EFFORT, like the Kolkata catalogue --
//    NOT confirmed against live console output for this exact AOI
//    yet. Run this script and check the PRE/POST image counts and
//    dates printed below before trusting the results. Widen a
//    window if it returns 0 images.
// ─────────────────────────────────────────────────────────────
var cyclones = [
  {
    name: 'Vayu',
    sar_pre_start: '2019-06-01', sar_pre_end: '2019-06-11',
    sar_post_start: '2019-06-13', sar_post_end: '2019-06-21',
    sar_note: '6-day revisit (S1A+S1B). NEAR-MISS -- closest approach ~50km offshore, 13 Jun 2019, no landfall. Wind/wave damage only near Porbandar (temple, fishing boats), not primarily inundation.',
    gpm_start: '2019-06-12', gpm_end: '2019-06-15',
    CN_base: 65,                    // AMC-I/II: mid-June, pre-monsoon, soil dry
    documented_max_depth_m: 0.3     // ESTIMATE -- weakest fold, expect minimal true flooding
  },
  {
    name: 'Tauktae',
    sar_pre_start: '2021-05-05', sar_pre_end: '2021-05-16',
    sar_post_start: '2021-05-18', sar_post_end: '2021-05-26',
    sar_note: '6-day revisit (S1A+S1B). DIRECT -- IMD landfall description places it between Porbandar and Mahuva; most severe cyclone to hit Gujarat in ~20 years.',
    gpm_start: '2021-05-17', gpm_end: '2021-05-20',
    CN_base: 65,                    // AMC-I/II: mid-May, pre-monsoon, soil dry
    documented_max_depth_m: 1.0     // ESTIMATE -- direct but surge was worse at Junagarh/Diu than at Porbandar itself
  },
  {
    name: 'Biparjoy',
    sar_pre_start: '2023-05-30', sar_pre_end: '2023-06-12',
    sar_post_start: '2023-06-14', sar_post_end: '2023-06-26',
    sar_note: '12-day revisit (S1A only, S1B dead since Dec-2021). MODERATE -- landfall ~150km north at Jakhau, Kutch, but 3,000+ evacuated from 31 villages in Porbandar district. Verify returned pass dates below.',
    gpm_start: '2023-06-14', gpm_end: '2023-06-17',
    CN_base: 70,                    // AMC-II: mid-June, closer to SW monsoon onset than the other two
    documented_max_depth_m: 0.6     // ESTIMATE -- moderate, not epicentral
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
    .filterBounds(porbandar)
    .filterDate(startDate, endDate)
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'))
    .select(['VV', 'VH']);
}


// ─────────────────────────────────────────────────────────────
// 5. FwDET DEPTH  (mechanics unchanged from Chennai/Puri/Kolkata)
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

  var pre  = applySpeckleFilter(preCol.map(toLinear).mean().clip(porbandar));
  var post = applySpeckleFilter(postCol.map(toLinear).mean().clip(porbandar));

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
      reducer: ee.Reducer.sum(), geometry: porbandar, scale: 90, maxPixels: 1e13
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
    flood_depth.reduceRegion({ reducer: ee.Reducer.mean(), geometry: porbandar, scale: 90, maxPixels: 1e13 }));

  print(c.name + ' — FwDET depth MAX (m)  [est. max = ' +
        c.documented_max_depth_m + ' m, ESTIMATE ONLY — not a validation target]:',
    flood_depth.reduceRegion({ reducer: ee.Reducer.max(), geometry: porbandar, scale: 90, maxPixels: 1e13 }));

  print(c.name + ' — FwDET depth p95 / p99 (m):',
    flood_depth.reduceRegion({
      reducer: ee.Reducer.percentile([95, 99]), geometry: porbandar, scale: 90, maxPixels: 1e13
    }));

  print(c.name + ' — pixels with WSE assigned (vs SAR flooded pixels above):',
    fw.wse.reduceRegion({ reducer: ee.Reducer.count(), geometry: porbandar, scale: 90, maxPixels: 1e13 }));

  print(c.name + ' — usable boundary anchor pixels after slope+DEM filter:',
    fw.boundary.selfMask().reduceRegion({ reducer: ee.Reducer.count(), geometry: porbandar, scale: 90, maxPixels: 1e13 }));

  var corrInput = ee.Image.cat([
    flood_depth.rename('depth'),
    slope_pct.rename('slope')
  ]);
  print(c.name + ' — depth vs slope correlation (reference only, see header note #2):',
    corrInput.reduceRegion({
      reducer: ee.Reducer.pearsonsCorrelation(),
      geometry: porbandar, scale: 90, maxPixels: 1e13
    }));

  // ═══ CONTEXT COVARIATES ════════════════════════════════════
  var gpmCol = ee.ImageCollection('NASA/GPM_L3/IMERG_V07')
    .filterDate(c.gpm_start, c.gpm_end)
    .filterBounds(porbandar)
    .select('precipitation');

  var gpmCount = gpmCol.size().getInfo();
  print(c.name + ' GPM IMERG image count:', gpmCount);

  var P_total, Pe, C_runoff;
  if (gpmCount === 0) {
    print('⚠️  ' + c.name + ' — GPM returned 0 images for ' + c.gpm_start +
          ' → ' + c.gpm_end + '. Rainfall covariates will export as zeros. ' +
          'FwDET depth is UNAFFECTED (it does not use rainfall).');
    P_total  = ee.Image(0).clip(porbandar).rename('rainfall_mm');
    Pe       = ee.Image(0).clip(porbandar).rename('effective_rain_mm');
    C_runoff = ee.Image(0).clip(porbandar).rename('runoff_coeff');
  } else {
    P_total = gpmCol.sum().clip(porbandar).rename('rainfall_mm');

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
      P_total.reduceRegion({ reducer: ee.Reducer.mean(), geometry: porbandar, scale: 90, maxPixels: 1e13 }));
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
    fileNamePrefix: 'Porbandar_SAR_FloodExtent_' + c.name,
    region: porbandar, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
  });

  Export.image.toDrive({
    image:          flood_depth.unmask(0).toFloat(),
    description:    'FloodDepth_FwDET_' + c.name,
    folder:         EXPORT_FOLDER,
    fileNamePrefix: 'Porbandar_FloodDepth_FwDET_' + c.name,
    region: porbandar, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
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
    fileNamePrefix: 'Porbandar_GNN_' + c.name,
    region: porbandar, scale: 90, crs: 'EPSG:4326', maxPixels: 1e13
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
print('SAR + FwDET DEPTH v1 — PORBANDAR');
print('  Extent →  Sentinel-1 SAR NDR change detection');
print('  Depth  →  FwDET (boundary anchors + inward WSE fill),');
print('            SAR+DEM only — rainfall is NOT used for depth.');
print('  3 cyclones (not 4 — see header note on why): Vayu (near-');
print('  miss, no landfall), Tauktae (direct), Biparjoy (moderate).');
print('  Arabian Sea basin — different season/climatology than the');
print('  Bay of Bengal cities (Puri, Kolkata), genuinely independent');
print('  events with no cyclone shared across cities.');
print('  ⚠️ SAR/GPM windows are BEST-EFFORT, unlike the Puri');
print('     catalogue which was confirmed against live output.');
print('     CHECK the PRE/POST image counts printed above for');
print('     every cyclone before trusting anything downstream.');
print('  CHECK THESE BEFORE TRUSTING DEPTHS:');
print('    1. DEM-zero excluded pixels vs AOI total.');
print('    2. Boundary anchor count vs SAR flooded pixels per');
print('       cyclone — Saurashtra terrain is untested here.');
print('    3. depth max/p95/p99 — there is deliberately NO depth cap.');
print('  documented_max_depth_m are ESTIMATES (no Porbandar field');
print('  survey found); they set the colour ramp only.');
print('══════════════════════════════════════════════════');
