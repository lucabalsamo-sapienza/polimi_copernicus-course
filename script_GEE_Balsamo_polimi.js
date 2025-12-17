// SHORELINE CHANGE ANALYSIS
// Copernicus Sentinel-2 + NDWI + vector export

// 1. Area of interest: polygon drawn in the GEE Code Editor (named `geometry`)
var aoi = geometry;                     // AOI = study polygon
Map.centerObject(aoi, 11);             // center map on AOI at zoom level 11

// 2. Years of interest ((EDIT ONLY THIS LIST))
var YEARS = [2017, 2020, 2024];        // list of years to analyse

// Sort years in ascending order
YEARS.sort(function(a, b) { return a - b; });

// First and last year for erosion/accretion comparison
var START_YEAR = YEARS[0];             // first year in the list
var END_YEAR   = YEARS[YEARS.length-1];// last year in the list

// Server-side list (ee.List) to use with .map()
var yearsList = ee.List(YEARS);

// Seasonal window (here summer, June–September)
var startMonth = 6;                    // start month of the season 
var endMonth   = 9;                    // end month of the season

// Cloud filters
var CLOUD_FILTER   = 60;               // max CLOUDY_PIXEL_PERCENTAGE at scene level
var MAX_CLOUD_PROB = 40;               // max cloud probability per pixel from S2_CLOUD_PROBABILITY

// Working resolution for extraction and vectorization
var exportResolutionMeters = 10;       // resolution in meters (Sentinel-2 = 10 m)

// Thresholds for removing inland water and tiny islands
var waterbodySizeMeters = 2000;        // inland waterbodies smaller than ~2 km removed
var islandSizeMeters    = 1000;        // offshore islands smaller than ~1 km removed

// 3. Copernicus Sentinel-2 datasets
var s2Sr     = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED');      // Sentinel-2 SR L2A
var s2Clouds = ee.ImageCollection('COPERNICUS/S2_CLOUD_PROBABILITY');  // cloud probability

// 4. Visualization parameters for map layers
var rgbVis = {                         // RGB visualization for S2 composites
  min: 0, max: 3000,
  bands: ['red', 'green', 'blue']
};
var ndwiVis = {                        // visualization for NDWI
  min: -1, max: 1,
  palette: ['brown', 'white', 'blue']
};
var waterVis = {                       // visualization for water mask (0/1)
  min: 0, max: 1,
  palette: ['white', 'blue']
};
var coastlineVis = {color: 'red'};     // default color for coastlines

// Image with pixel area in km² (reused for all area calculations)
var pixelAreaKm2 = ee.Image.pixelArea().divide(1e6);

// =====================================================
// 5. SUPPORT FUNCTIONS
// =====================================================

// 5.1 Remove inland waterbodies and tiny islands
function removeInlandWaterAndIslands(waterImage) {
  // waterImage is binary: 0 = land, 1 = water
  waterImage = waterImage.int();       // ensure integer band "water"

  // Connected pixel thresholds corresponding to waterbodySizeMeters and islandSizeMeters
  var connectedPixelsLand = ee.Number(waterbodySizeMeters)
    .divide(exportResolutionMeters).int();

  var connectedPixelsWater = ee.Number(islandSizeMeters)
    .divide(exportResolutionMeters).int();

  // Remove small inland waterbodies (connected components on land)
  var landFilled = waterImage.addBands(waterImage)
    .reduceConnectedComponents(
      ee.Reducer.median(), 'water', connectedPixelsLand)
    .unmask(99).eq(99).and(waterImage.neq(0));

  // Remove small offshore islands (connected components on water)
  var waterFilled = landFilled.addBands(landFilled)
    .reduceConnectedComponents(
      ee.Reducer.median(), 'water_1', connectedPixelsWater)
    .unmask(99).eq(99).and(landFilled.neq(1));

  // Return cleaned coastal water mask (band name "water")
  return waterFilled.rename('water');
}

// 5.2 Get cloud-masked Sentinel-2 collection for a given year
function getS2MaskedCollectionForYear(year) {
  year = ee.Number(year);
  var start = ee.Date.fromYMD(year, startMonth, 1);            // season start date
  var end   = ee.Date.fromYMD(year, endMonth, 30);             // season end date

  var dateFilter   = ee.Filter.date(start, end);               // temporal filter
  var boundsFilter = ee.Filter.bounds(aoi);                    // spatial filter on AOI

  // Sentinel-2 SR filtered by date, AOI and scene cloudiness
  var s2Year = s2Sr
    .filter(dateFilter)
    .filter(boundsFilter)
    .filter(ee.Filter.lte('CLOUDY_PIXEL_PERCENTAGE', CLOUD_FILTER));

  // Corresponding S2 cloud probability collection
  var s2CloudsYear = s2Clouds
    .filter(dateFilter)
    .filter(boundsFilter);

  // Join SR and cloud probability using system:index
  var joined = ee.Join.saveFirst('cloud_mask').apply({
    primary: s2Year,
    secondary: s2CloudsYear,
    condition: ee.Filter.equals({
      leftField: 'system:index',
      rightField: 'system:index'
    })
  });

  // Apply per-pixel cloud mask
  var addCloudMask = function(img) {
    var cloudProb  = ee.Image(img.get('cloud_mask')).select('probability');
    var isNotCloud = cloudProb.lt(MAX_CLOUD_PROB);             // keep only low-probability pixels
    return img.updateMask(isNotCloud)
      .copyProperties(img, ['system:time_start']);             // keep time stamp
  };

  // Final cloud-masked collection
  var s2Masked = ee.ImageCollection(joined).map(addCloudMask);
  return s2Masked;
}

// 5.3 Build seasonal median S2 composite for a year
function getCompositeForYear(year) {
  var s2Masked = getS2MaskedCollectionForYear(year);           // cloud-masked collection

  var composite = s2Masked.median().clip(aoi)                  // seasonal median + AOI clip
    .select(                                                   // select useful bands
      ['B2',  'B3',   'B4',  'B8',   'B11',   'B12'],
      ['blue','green','red','nir','swir1','swir2']             // rename to readable names
    )
    .set('year', year);                                        // store year metadata

  return composite;
}

// 5.4 Build coastal water mask for a given year (image with metadata)
function getWaterMaskForYear(year) {
  year = ee.Number(year);

  var composite = getCompositeForYear(year);                   // seasonal composite

  // Compute NDWI = (G - NIR) / (G + NIR)
  var ndwi = composite.normalizedDifference(['green', 'nir'])
    .rename('NDWI')
    .focal_mean(1);                                            // light spatial smoothing

  // Fixed threshold: NDWI > 0 → water
  var threshold = 0;
  var water = ndwi.gt(threshold).rename('water');              // binary image 0/1

  // Clean inland water and tiny islands
  var coastalWater = removeInlandWaterAndIslands(water);

  // Compute total coastal water area (km²) within AOI
  var waterArea = coastalWater.updateMask(coastalWater)        // keep only water pixels
    .multiply(pixelAreaKm2)                                    // convert pixel area to km²
    .reduceRegion({
      reducer: ee.Reducer.sum(),                               // sum all areas
      geometry: aoi,
      scale: exportResolutionMeters,
      maxPixels: 1e9
    }).get('water');                                           // value for band "water"

  // Attach metadata to the image
  coastalWater = coastalWater.set({
    'year': year,
    'waterArea_km2': waterArea,
    'ndwi_threshold': threshold
  });

  return coastalWater;
}

// 5.5 Convert polygons to simplified coastline polylines
function simplifyAndExtractCoastline(vectors) {
  var processedVectors = vectors.map(function(f) {
    var geom = f.geometry()
      .simplify({maxError: exportResolutionMeters});           // simplify geometry
    var coords = geom.coordinates();                           // polygon coordinates

    var bufferDistance = ee.Number(exportResolutionMeters).multiply(-1); // negative buffer

    // Convert to MultiLineString and intersect with buffered AOI
    var lineGeom = ee.Geometry.MultiLineString(coords)
      .intersection(
        aoi.buffer(bufferDistance),
        ee.ErrorMargin(exportResolutionMeters)
      );

    return f.setGeometry(lineGeom);                            // replace geometry with coastline
  });

  return processedVectors;
}

// 5.6 Extract coastline from a coastal water mask image
function extractCoastlineFromWater(image) {
  image = ee.Image(image);

  var year       = ee.Number(image.get('year'));               // read year metadata
  var waterArea  = image.get('waterArea_km2');                 // water area
  var threshold  = image.get('ndwi_threshold');                // NDWI threshold

  // Vectorize coastal water mask into polygons
  var vectors = image.selfMask()                               // keep only water (1)
    .reduceToVectors({
      geometry: aoi,
      scale: exportResolutionMeters,
      eightConnected: true,
      maxPixels: 1e10,
      tileScale: 4
    });

  // Convert polygons to coastlines and add attributes
  var coastline = simplifyAndExtractCoastline(vectors)
    .map(function(f) {
      var yearNum = year.toInt();                              // year as integer
      var yearStr = yearNum.format();                          // year as string, e.g. "2019"
      return f.set({
        'year': yearNum,                                       // numeric field "year"
        'shoreline_id': yearStr.cat('_S2_NDWI'),               // text id "2019_S2_NDWI"
        'waterArea_km2': waterArea,                            // water area for that year
        'ndwi_threshold': threshold                            // NDWI threshold used
      });
    });

  return coastline;                                            // FeatureCollection of polylines
}

// =====================================================
// 6. BUILD MULTI-YEAR COLLECTIONS
// =====================================================

// 6.1 Coastal water masks for all years in YEARS
var waterMasks = ee.ImageCollection(
  yearsList.map(getWaterMaskForYear)                           // apply function to each year
);

// Console check: list of years and corresponding water areas
print('Years:', waterMasks.aggregate_array('year'));
print('Water area per year (km²):',
      waterMasks.aggregate_array('waterArea_km2'));

// 6.2 Coastlines for all years (single FeatureCollection)
var coastlinesAll = ee.FeatureCollection(
  waterMasks.map(extractCoastlineFromWater)                    // extract coastline for each mask
).flatten();                                                   // merge all FCs into one

print('All coastlines (multi-year):', coastlinesAll.limit(10));

// =====================================================
// 7. MAP VISUALIZATION
// =====================================================

// Build composite and NDWI for the last year (END_YEAR) as background
var compositeLast = getCompositeForYear(END_YEAR);
var ndwiLast = compositeLast.normalizedDifference(['green','nir'])
  .rename('NDWI');

// Add last-year RGB composite to the map
Map.addLayer(compositeLast, rgbVis, 'S2 Composite ' + END_YEAR, true);
// Add last-year NDWI (hidden by default)
Map.addLayer(ndwiLast, ndwiVis, 'NDWI ' + END_YEAR, false);

// Retrieve last-year water mask and add to the map
var waterLast = waterMasks.filter(ee.Filter.eq('year', END_YEAR)).first();
Map.addLayer(waterLast, waterVis, 'Water mask ' + END_YEAR, false);

// Color palette for coastlines of different years
var colors = ['ff0000', '00ff00', '0000ff', 'ffa500', '800080',
              '00ffff', 'ff00ff', '808000', '008080', '000000'];

// Add each year's coastline as a separate layer
YEARS.forEach(function(y, idx) {
  var fcYear = coastlinesAll.filter(ee.Filter.eq('year', y));  // coastline for that year
  var color = colors[idx % colors.length];                     // pick a color
  Map.addLayer(fcYear,
               {color: color},
               'Coastline ' + y);                              // layer name
});

// =====================================================
// 8. EROSION / ACCRETION BETWEEN FIRST AND LAST YEAR
// =====================================================

// Extract binary water masks (1=water) for first and last year
var waterStart = ee.Image(
  waterMasks.filter(ee.Filter.eq('year', START_YEAR)).first()
).eq(1);   // water in START_YEAR

var waterEnd = ee.Image(
  waterMasks.filter(ee.Filter.eq('year', END_YEAR)).first()
).eq(1);   // water in END_YEAR

// EROSION = shoreline retreat = land -> water
// land (0) in START_YEAR, water (1) in END_YEAR
var erosion = waterEnd.and(waterStart.not()).rename('erosion');

// ACCRETION = shoreline advance = water -> land
// water (1) in START_YEAR, land (0) in END_YEAR
var accretion = waterStart.and(waterEnd.not()).rename('accretion');

// Build change image: 0 = stable, 1 = erosion, 2 = accretion
var changeImage = erosion.multiply(1).add(accretion.multiply(2));

// Palette: white = stable, red = accretion, blue = erosion
var changePalette = ['ffffff', 'ff0000', '0000ff'];

// Add erosion/accretion map to the viewer
Map.addLayer(
  changeImage,
  {min: 0, max: 2, palette: changePalette},
  'Shoreline change ' + START_YEAR + '-' + END_YEAR +
  ' red=accretion, blue=erosion'
);

// Compute total erosion area (km²) in the AOI
var erosionArea = erosion.updateMask(erosion)                  // keep only erosion pixels
  .multiply(pixelAreaKm2)                                      // convert to km²
  .reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: aoi,
    scale: exportResolutionMeters,
    maxPixels: 1e9
  }).get('erosion');

// Compute total accretion area (km²) in the AOI
var accretionArea = accretion.updateMask(accretion)
  .multiply(pixelAreaKm2)
  .reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: aoi,
    scale: exportResolutionMeters,
    maxPixels: 1e9
  }).get('accretion');

// Print areas to the console
print('Erosion area between ' + START_YEAR + ' and ' + END_YEAR + ' (km²):',
      erosionArea);
print('Accretion area between ' + START_YEAR + ' and ' + END_YEAR + ' (km²):',
      accretionArea);

// =====================================================
// 9. VECTOR EXPORTS
// =====================================================

// 9.1 Export multi-year coastlines as shapefile
Export.table.toDrive({
  collection: coastlinesAll,                                   // all coastlines
  description: 'S2_Coastlines_' + START_YEAR + '_' + END_YEAR, // task/file name
  fileFormat: 'SHP'                                            // shapefile format
});

// 9.2 Export erosion / accretion polygons between first and last year

// Convert erosion pixels to polygons
var erosionPolygons = erosion
  .updateMask(erosion)
  .selfMask()
  .reduceToVectors({
    geometry: aoi,
    scale: exportResolutionMeters,
    maxPixels: 1e10,
    tileScale: 4
  })
  .map(function(f) {
    return f.set({
      'type': 'erosion',                                       // type = erosion
      'fromYear': START_YEAR,                                  // initial year
      'toYear': END_YEAR                                       // final year
    });
  });

// Convert accretion pixels to polygons
var accretionPolygons = accretion
  .updateMask(accretion)
  .selfMask()
  .reduceToVectors({
    geometry: aoi,
    scale: exportResolutionMeters,
    maxPixels: 1e10,
    tileScale: 4
  })
  .map(function(f) {
    return f.set({
      'type': 'accretion',                                     // type = accretion
      'fromYear': START_YEAR,
      'toYear': END_YEAR
    });
  });

// Merge erosion and accretion polygons into a single FC
var changePolygons = erosionPolygons.merge(accretionPolygons);

print('Change polygons (for export):', changePolygons.limit(10));

// Export change polygons as shapefile
Export.table.toDrive({
  collection: changePolygons,
  description: 'S2_ErosionAccretion_' + START_YEAR + '_' + END_YEAR,
  fileFormat: 'SHP'
});
