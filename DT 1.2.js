


var PROJECT = 'dream-team-516100';

var ASSET_ID =
  'projects/dream-team-516100/assets/tz_wards_2022_gee';

var DRIVE_FOLDER = 'AGE418_1.2_preprocessing';

var START_DATE = '2016-01-01';
var END_DATE = '2027-01-01';   // Exclusive end date

var MAP_YEAR = 2024;

// Cloud masking
var CLOUD_SCORE_THRESHOLD = 0.60;
var MAX_CLOUD_PERCENT = 80;

// Sentinel-2 Level-1C is used before this date.
// Sentinel-2 Level-2A is used from this date.
var L2A_START = '2019-01-01';

// Processing scales
var SATELLITE_SCALE = 100;
var CLIMATE_SCALE = 6000;

// Climatological reference period
var BASE_START = '1991-01-01';
var BASE_END = '2021-01-01';

// Districts
var DISTRICT_NAMES = ['Kondoa', 'Bahi'];


// ============================================================================
// 2. STUDY AREA
// ============================================================================

var nationalWards = ee.FeatureCollection(ASSET_ID);

var wards = nationalWards
  .filter(ee.Filter.eq('reg_name', 'Dodoma'))
  .filter(ee.Filter.inList('dist_name', DISTRICT_NAMES))
  .map(function(feature) {

    return ee.Feature(feature.geometry(), {
      DISTRICT: feature.get('dist_name'),
      WARD: feature.get('ward_name'),
      COUNCIL: feature.get('counc_name')
    });

  });

var districts = ee.FeatureCollection(
  DISTRICT_NAMES.map(function(name) {

    var districtWards = wards.filter(
      ee.Filter.eq('DISTRICT', name)
    );

    return ee.Feature(
      districtWards.geometry().dissolve(100),
      {DISTRICT: name}
    );

  })
);

var studyArea = districts.geometry();

print('STUDY AREA');
print('Number of wards:', wards.size());
print('Wards by district:', wards.aggregate_histogram('DISTRICT'));
print('District boundaries:', districts);

Map.centerObject(studyArea, 8);
Map.setOptions('ROADMAP');


// ============================================================================
// 3. STUDY AREA BOUNDARIES AND CROPLAND MASK
// ============================================================================

// ESA WorldCover 2021.
// Class 40 represents cropland.

var worldCover = ee.ImageCollection('ESA/WorldCover/v200')
  .first()
  .select('Map');

var croplandMask = worldCover.eq(40).clip(studyArea);

// Boundary image: drawing the boundaries as raster reduces map complexity.

var districtBoundaryImage = ee.Image().byte().paint({
  featureCollection: districts,
  color: 1,
  width: 2
});

var wardBoundaryImage = ee.Image().byte().paint({
  featureCollection: wards,
  color: 1,
  width: 1
});

// Only the study area and district boundaries are initially displayed.

Map.addLayer(
  districtBoundaryImage,
  {min: 0, max: 1, palette: ['000000']},
  'District boundaries',
  true
);

Map.addLayer(
  wardBoundaryImage,
  {min: 0, max: 1, palette: ['ffffff']},
  'Ward boundaries',
  false
);

Map.addLayer(
  croplandMask.selfMask(),
  {min: 1, max: 1, palette: ['f096ff']},
  'ESA WorldCover cropland',
  false
);

print('Cropland mask prepared from ESA WorldCover 2021.');
print('Cropland class: 40');


// ============================================================================
// 4. SENTINEL-1 DATA ACQUISITION
// ============================================================================

// Sentinel-1 Ground Range Detected data.
// Earth Engine provides calibrated and terrain-corrected GRD backscatter.
// VV and VH values are supplied in decibels (dB).

var sentinel1 = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(studyArea)
  .filterDate(START_DATE, END_DATE)
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.eq('resolution_meters', 10))
  .filter(
    ee.Filter.listContains(
      'transmitterReceiverPolarisation',
      'VV'
    )
  )
  .filter(
    ee.Filter.listContains(
      'transmitterReceiverPolarisation',
      'VH'
    )
  );

print('SENTINEL-1 DATA');
print('Total Sentinel-1 scenes:', sentinel1.size());

print(
  'Sentinel-1 scenes by orbit pass:',
  sentinel1.aggregate_histogram('orbitProperties_pass')
);

print(
  'Sentinel-1 scenes by satellite:',
  sentinel1.aggregate_histogram('platform_number')
);


// ============================================================================
// 5. SENTINEL-1 PREPROCESSING AND RADAR INDICATORS
// ============================================================================

// Convert dB to linear backscatter.

function dbToLinear(image) {

  return ee.Image(10).pow(image.divide(10));

}


// Calculate radar vegetation indicators.

function calculateRadarIndicators(image) {

  var vvDb = image.select('VV');
  var vhDb = image.select('VH');

  var vvLinear = dbToLinear(vvDb);
  var vhLinear = dbToLinear(vhDb);

  var vhvvDb = vhDb.subtract(vvDb)
    .rename('VH_VV_dB');

  var vvVhRatio = vvLinear.divide(vhLinear)
    .rename('VV_VH_ratio');

  var vhVvRatio = vhLinear.divide(vvLinear)
    .rename('VH_VV_ratio');

  var rvi = vhLinear.multiply(4)
    .divide(vvLinear.add(vhLinear))
    .rename('RVI');

  return image.select(['VV', 'VH'])
    .rename(['VV_dB', 'VH_dB'])
    .addBands(vhvvDb)
    .addBands(vvVhRatio)
    .addBands(vhVvRatio)
    .addBands(rvi)
    .copyProperties(image, ['system:time_start']);

}


// Apply the indicator function to all scenes.

var sentinel1Indicators = sentinel1.map(
  calculateRadarIndicators
);

// Annual Sentinel-1 composite for the selected map year.

var s1Annual = sentinel1Indicators
  .filterDate(
    MAP_YEAR + '-01-01',
    (MAP_YEAR + 1) + '-01-01'
  )
  .median()
  .clip(studyArea);

print('SENTINEL-1 PREPROCESSING');
print('Radar indicators generated: VV, VH, VH/VV, VV/VH and RVI.');


// Display only the RVI map initially.

var rviVisualization = {
  min: 0,
  max: 1,
  palette: [
    'a6611a',
    'dfc27d',
    'f5f5f5',
    '80cdc1',
    '018571'
  ]
};

Map.addLayer(
  s1Annual.select('RVI'),
  rviVisualization,
  'Sentinel-1 RVI ' + MAP_YEAR,
  false
);


// ============================================================================
// 6. SENTINEL-2 DATA ACQUISITION
// ============================================================================

// Sentinel-2 Level-1C: Top of Atmosphere reflectance.

var s2L1C = ee.ImageCollection('COPERNICUS/S2_HARMONIZED')
  .filterBounds(studyArea)
  .filterDate(START_DATE, L2A_START)
  .filter(
    ee.Filter.lte(
      'CLOUDY_PIXEL_PERCENTAGE',
      MAX_CLOUD_PERCENT
    )
  );

// Sentinel-2 Level-2A: Surface reflectance.

var s2L2A = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(studyArea)
  .filterDate(L2A_START, END_DATE)
  .filter(
    ee.Filter.lte(
      'CLOUDY_PIXEL_PERCENTAGE',
      MAX_CLOUD_PERCENT
    )
  );

// Cloud Score+ quality collection.

var cloudScore = ee.ImageCollection(
  'GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED'
);

// Selected Sentinel-2 bands.

var S2_BANDS = [
  'B2',
  'B3',
  'B4',
  'B5',
  'B6',
  'B7',
  'B8',
  'B8A',
  'B11',
  'B12'
];

print('SENTINEL-2 DATA');
print('Level-1C scenes:', s2L1C.size());
print('Level-2A scenes:', s2L2A.size());


// ============================================================================
// 7. SENTINEL-2 CLOUD MASKING AND PREPROCESSING
// ============================================================================

// Level-1C cloud masking using Cloud Score+.

function processS2L1C(image) {

  var linked = image.linkCollection(
    cloudScore,
    ['cs_cdf']
  );

  var clearMask = linked.select('cs_cdf')
    .gte(CLOUD_SCORE_THRESHOLD);

  var result = linked.select(S2_BANDS)
    .divide(10000)
    .updateMask(clearMask);

  return result.copyProperties(
    image,
    ['system:time_start', 'MGRS_TILE']
  );

}


// Level-2A cloud and shadow masking.
// SCL classes removed: 0, 1, 3, 8, 9 and 10.

function processS2L2A(image) {

  var linked = image.linkCollection(
    cloudScore,
    ['cs_cdf']
  );

  var scl = linked.select('SCL');

  var sclMask = scl.neq(0)
    .and(scl.neq(1))
    .and(scl.neq(3))
    .and(scl.neq(8))
    .and(scl.neq(9))
    .and(scl.neq(10));

  var cloudMask = linked.select('cs_cdf')
    .gte(CLOUD_SCORE_THRESHOLD);

  var finalMask = sclMask.and(cloudMask);

  var result = linked.select(S2_BANDS)
    .divide(10000)
    .updateMask(finalMask);

  return result.copyProperties(
    image,
    ['system:time_start', 'MGRS_TILE']
  );

}


// Process both products and merge them.

var processedL1C = s2L1C.map(processS2L1C);

var processedL2A = s2L2A.map(processS2L2A);

var sentinel2 = processedL1C.merge(processedL2A)
  .sort('system:time_start');

print('Total processed Sentinel-2 scenes:', sentinel2.size());


// ============================================================================
// 8. SENTINEL-2 COMPOSITES AND VEGETATION INDICES
// ============================================================================

// Function to create a composite and calculate NDVI.

function createS2Composite(collection) {

  var composite = collection.median();

  var ndvi = composite.normalizedDifference([
    'B8',
    'B4'
  ]).rename('NDVI');

  var clearCount = collection.select('B4')
    .count()
    .rename('CLEAR_COUNT');

  return composite
    .addBands(ndvi)
    .addBands(clearCount);

}


// Annual Sentinel-2 composite.

var s2Year = sentinel2.filterDate(
  MAP_YEAR + '-01-01',
  (MAP_YEAR + 1) + '-01-01'
);

var s2Annual = createS2Composite(s2Year)
  .clip(studyArea);

print('SENTINEL-2 PREPROCESSING');
print('Annual composite year:', MAP_YEAR);
print('Number of scenes in selected year:', s2Year.size());


// Sentinel-2 visualisation parameters.

var ndviVisualization = {
  min: 0,
  max: 0.8,
  palette: [
    'a6611a',
    'dfc27d',
    'f5f5f5',
    '80cdc1',
    '018571'
  ]
};

var falseColourVisualization = {
  bands: ['B8', 'B4', 'B3'],
  min: 0.02,
  max: 0.40,
  gamma: 1.2
};

var trueColourVisualization = {
  bands: ['B4', 'B3', 'B2'],
  min: 0.02,
  max: 0.30,
  gamma: 1.2
};


// Display NDVI as the main optical map.

Map.addLayer(
  s2Annual.select('NDVI'),
  ndviVisualization,
  'Sentinel-2 NDVI ' + MAP_YEAR,
  true
);

Map.addLayer(
  s2Annual,
  falseColourVisualization,
  'Sentinel-2 false colour ' + MAP_YEAR,
  false
);

Map.addLayer(
  s2Annual,
  trueColourVisualization,
  'Sentinel-2 true colour ' + MAP_YEAR,
  false
);

Map.addLayer(
  s2Annual.select('CLEAR_COUNT'),
  {
    min: 0,
    max: 15,
    palette: ['red', 'yellow', 'green']
  },
  'Sentinel-2 clear observations',
  false
);


// ============================================================================
// 9. CHIRPS RAINFALL DATA
// ============================================================================

// CHIRPS v3 daily rainfall.
// The precipitation band is measured in mm/day.

var chirps = ee.ImageCollection(
  'UCSB-CHC/CHIRPS/V3/DAILY_RNL'
)
  .filterBounds(studyArea)
  .filterDate(START_DATE, END_DATE)
  .select('precipitation');

print('CHIRPS DATA');
print('Number of daily rainfall images:', chirps.size());

print(
  'Latest CHIRPS acquisition date:',
  ee.Date(
    chirps.aggregate_max('system:time_start')
  ).format('YYYY-MM-dd')
);


// Annual rainfall image.

function annualRainfall(year) {

  var start = ee.Date.fromYMD(year, 1, 1);

  var end = start.advance(1, 'year');

  return chirps
    .filterDate(start, end)
    .sum()
    .rename('Annual_Rainfall_mm')
    .set('year', year)
    .clip(studyArea);

}


// Mean annual rainfall for the selected map year.

var rainfallAnnual = annualRainfall(MAP_YEAR);

var rainfallVisualization = {
  min: 400,
  max: 1200,
  palette: [
    'fff7ec',
    'fdd49e',
    'fc8d59',
    'd7301f',
    '7f0000'
  ]
};

Map.addLayer(
  rainfallAnnual,
  rainfallVisualization,
  'CHIRPS annual rainfall ' + MAP_YEAR,
  false
);


// Long-term rainfall reference: 1991-2020.

var rainfallBaseline = chirps
  .filterDate(BASE_START, BASE_END)
  .mean()
  .multiply(365)
  .rename('Mean_Daily_Rainfall')
  .clip(studyArea);

print('Rainfall reference period:', BASE_START, 'to', BASE_END);


// ============================================================================
// 10. ERA5-LAND TEMPERATURE DATA
// ============================================================================

// ERA5-Land daily aggregated temperature.
// Original temperature units: Kelvin.
// Conversion: Celsius = Kelvin - 273.15.

var era5 = ee.ImageCollection(
  'ECMWF/ERA5_LAND/DAILY_AGGR'
)
  .filterBounds(studyArea)
  .filterDate(START_DATE, END_DATE)
  .select([
    'temperature_2m',
    'temperature_2m_min',
    'temperature_2m_max'
  ])
  .map(function(image) {

    var temperature = image.subtract(273.15);

    return temperature.rename([
      'Tmean_C',
      'Tmin_C',
      'Tmax_C'
    ]).copyProperties(
      image,
      ['system:time_start']
    );

  });

print('ERA5-LAND DATA');
print('Number of daily temperature images:', era5.size());


// Annual temperature composite.

function annualTemperature(year) {

  var start = ee.Date.fromYMD(year, 1, 1);

  var end = start.advance(1, 'year');

  return era5
    .filterDate(start, end)
    .mean()
    .set('year', year)
    .clip(studyArea);

}


var temperatureAnnual = annualTemperature(MAP_YEAR);

var temperatureVisualization = {
  min: 18,
  max: 30,
  palette: [
    '313695',
    '74add1',
    'ffffbf',
    'f46d43',
    'a50026'
  ]
};

Map.addLayer(
  temperatureAnnual.select('Tmean_C'),
  temperatureVisualization,
  'ERA5-Land mean temperature ' + MAP_YEAR,
  false
);


// ============================================================================
// 11. ANNUAL DISTRICT-LEVEL STATISTICS
// ============================================================================

// This section creates annual rainfall and temperature statistics
// for Kondoa and Bahi.

var years = ee.List.sequence(2016, 2026);

var annualClimateStatistics = ee.FeatureCollection(
  years.map(function(year) {

    year = ee.Number(year);

    var rainImage = annualRainfall(year);

    var tempImage = annualTemperature(year);

    var rainStats = rainImage.reduceRegions({
      collection: districts,
      reducer: ee.Reducer.mean(),
      scale: CLIMATE_SCALE,
      tileScale: 4
    });

    var tempStats = tempImage.reduceRegions({
      collection: districts,
      reducer: ee.Reducer.mean(),
      scale: CLIMATE_SCALE,
      tileScale: 4
    });

    var combined = rainStats.map(function(feature) {

      var districtName = feature.get('DISTRICT');

      var matchingTemperature = tempStats.filter(
        ee.Filter.eq('DISTRICT', districtName)
      ).first();

      return ee.Feature(null, {
        YEAR: year,
        DISTRICT: districtName,
        ANNUAL_RAINFALL_MM: feature.get('mean'),
        MEAN_TEMPERATURE_C: matchingTemperature.get('Tmean_C'),
        MIN_TEMPERATURE_C: matchingTemperature.get('Tmin_C'),
        MAX_TEMPERATURE_C: matchingTemperature.get('Tmax_C')
      });

    });

    return combined;

  }).flatten()
);

print('ANNUAL CLIMATE STATISTICS');
print(annualClimateStatistics);


// ============================================================================
// 12. SATELLITE STATISTICS FOR THE SELECTED YEAR
// ============================================================================

// Calculate mean Sentinel-1 and Sentinel-2 indicators by district.

var s1DistrictStatistics = s1Annual.reduceRegions({
  collection: districts,
  reducer: ee.Reducer.mean(),
  scale: SATELLITE_SCALE,
  tileScale: 4
});

var s2DistrictStatistics = s2Annual.select([
  'NDVI',
  'CLEAR_COUNT'
]).reduceRegions({
  collection: districts,
  reducer: ee.Reducer.mean(),
  scale: SATELLITE_SCALE,
  tileScale: 4
});

print('SENTINEL-1 DISTRICT STATISTICS');
print(s1DistrictStatistics);

print('SENTINEL-2 DISTRICT STATISTICS');
print(s2DistrictStatistics);


// ============================================================================
// 13. SCENE INVENTORIES
// ============================================================================

// Sentinel-1 acquisition inventory.

var s1Inventory = ee.FeatureCollection(
  sentinel1.map(function(image) {

    return ee.Feature(null, {
      DATE: image.date().format('YYYY-MM-dd'),
      PLATFORM: image.get('platform_number'),
      ORBIT_PASS: image.get('orbitProperties_pass'),
      RELATIVE_ORBIT: image.get('relativeOrbitNumber_start'),
      INSTRUMENT_MODE: image.get('instrumentMode'),
      POLARISATION: 'VV and VH'
    });

  })
);

print('SENTINEL-1 INVENTORY');
print('Inventory records:', s1Inventory.size());


// Sentinel-2 acquisition inventory.

var s2InventoryL1 = ee.FeatureCollection(
  s2L1C.map(function(image) {

    return ee.Feature(null, {
      DATE: image.date().format('YYYY-MM-dd'),
      PRODUCT: 'Level-1C',
      TILE: image.get('MGRS_TILE'),
      CLOUD_PERCENT: image.get('CLOUDY_PIXEL_PERCENTAGE')
    });

  })
);

var s2InventoryL2 = ee.FeatureCollection(
  s2L2A.map(function(image) {

    return ee.Feature(null, {
      DATE: image.date().format('YYYY-MM-dd'),
      PRODUCT: 'Level-2A',
      TILE: image.get('MGRS_TILE'),
      CLOUD_PERCENT: image.get('CLOUDY_PIXEL_PERCENTAGE')
    });

  })
);

var s2Inventory = s2InventoryL1.merge(s2InventoryL2);

print('SENTINEL-2 INVENTORY');
print('Inventory records:', s2Inventory.size());


// ============================================================================
// 14. DATA COVERAGE SUMMARY
// ============================================================================

function coverageFeature(name, collection) {

  return ee.Feature(null, {

    DATASET: name,

    NUMBER_OF_IMAGES: collection.size(),

    FIRST_ACQUISITION: ee.Date(
      collection.aggregate_min('system:time_start')
    ).format('YYYY-MM-dd'),

    LAST_ACQUISITION: ee.Date(
      collection.aggregate_max('system:time_start')
    ).format('YYYY-MM-dd')

  });

}


var dataCoverage = ee.FeatureCollection([

  coverageFeature('Sentinel-1 GRD', sentinel1),

  coverageFeature('Sentinel-2 Level-1C', s2L1C),

  coverageFeature('Sentinel-2 Level-2A', s2L2A),

  coverageFeature('CHIRPS v3 daily rainfall', chirps),

  coverageFeature('ERA5-Land daily temperature', era5)

]);

print('DATA COVERAGE SUMMARY');
print(dataCoverage);


// ============================================================================
// 15. EXPORTS TO GOOGLE DRIVE
// ============================================================================

// Export descriptions are deliberately short to avoid
// the "Description length exceeds maximum" error.


// T1: Sentinel-1 inventory.

Export.table.toDrive({
  collection: s1Inventory,
  description: 'T1_S1_inventory',
  folder: DRIVE_FOLDER,
  fileFormat: 'CSV'
});


// T2: Sentinel-2 inventory.

Export.table.toDrive({
  collection: s2Inventory,
  description: 'T2_S2_inventory',
  folder: DRIVE_FOLDER,
  fileFormat: 'CSV'
});


// T3: Annual rainfall and temperature statistics.

Export.table.toDrive({
  collection: annualClimateStatistics,
  description: 'T3_annual_climate',
  folder: DRIVE_FOLDER,
  fileFormat: 'CSV'
});


// T4: Sentinel-1 district statistics.

Export.table.toDrive({
  collection: s1DistrictStatistics,
  description: 'T4_S1_district_stats',
  folder: DRIVE_FOLDER,
  fileFormat: 'CSV'
});


// T5: Sentinel-2 district statistics.

Export.table.toDrive({
  collection: s2DistrictStatistics,
  description: 'T5_S2_district_stats',
  folder: DRIVE_FOLDER,
  fileFormat: 'CSV'
});


// T6: Data coverage.

Export.table.toDrive({
  collection: dataCoverage,
  description: 'T6_data_coverage',
  folder: DRIVE_FOLDER,
  fileFormat: 'CSV'
});


// G1: Sentinel-1 annual indicators.

Export.image.toDrive({
  image: s1Annual.select([
    'VV_dB',
    'VH_dB',
    'VH_VV_dB',
    'VV_VH_ratio',
    'VH_VV_ratio',
    'RVI'
  ]).toFloat(),

  description: 'G1_S1_annual',

  folder: DRIVE_FOLDER,

  region: studyArea,

  scale: 30,

  crs: 'EPSG:4326',

  maxPixels: 1e10
});


// G2: Sentinel-2 annual composite and NDVI.

Export.image.toDrive({
  image: s2Annual.select([
    'B2',
    'B3',
    'B4',
    'B8',
    'B11',
    'B12',
    'NDVI',
    'CLEAR_COUNT'
  ]).toFloat(),

  description: 'G2_S2_annual',

  folder: DRIVE_FOLDER,

  region: studyArea,

  scale: 30,

  crs: 'EPSG:4326',

  maxPixels: 1e10
});


// G3: Annual rainfall.

Export.image.toDrive({
  image: rainfallAnnual.toFloat(),

  description: 'G3_CHIRPS_rain',

  folder: DRIVE_FOLDER,

  region: studyArea,

  scale: 5566,

  crs: 'EPSG:4326',

  maxPixels: 1e10
});


// G4: Annual temperature.

Export.image.toDrive({
  image: temperatureAnnual.toFloat(),

  description: 'G4_ERA5_temp',

  folder: DRIVE_FOLDER,

  region: studyArea,

  scale: 11132,

  crs: 'EPSG:4326',

  maxPixels: 1e10
});


print('====================================================');
print('PROCESSING SCRIPT COMPLETED');
print('Check the Tasks tab to run the export tasks.');
print('Google Drive folder:', DRIVE_FOLDER);
print('Map year:', MAP_YEAR);
print('Study period:', START_DATE, 'to', END_DATE);
print('====================================================');

// ============================================================================
// 16. PROFESSIONAL MAP PRESENTATION PANEL
// ============================================================================

// Remove previous map layers to avoid duplicated views.
// The presentation panel will control which raster is displayed.

Map.layers().reset([]);

Map.setOptions('ROADMAP');
Map.setControlVisibility({
  all: true,
  scaleControl: true,
  zoomControl: true,
  mapTypeControl: true,
  layerList: true,
  fullscreenControl: true
});


// ---------------------------------------------------------------------------
// 16.1 DEFINE MAP VIEWS
// ---------------------------------------------------------------------------

// Each view contains:
// image       = raster to display
// title       = map title
// units       = measurement units
// min/max     = legend range
// palette     = colour palette
// description = interpretation of the map

var mapViews = {

  'NDVI': {
    image: s2Annual.select('NDVI'),
    title: 'NORMALIZED DIFFERENCE VEGETATION INDEX (NDVI)',
    units: 'NDVI (dimensionless)',
    min: 0,
    max: 0.8,
    palette: [
      'a6611a',
      'dfc27d',
      'f5f5f5',
      '80cdc1',
      '018571'
    ],
    description: 'Vegetation greenness and density. Higher values generally indicate healthier vegetation.'
  },

  'RVI': {
    image: s1Annual.select('RVI'),
    title: 'RADAR VEGETATION INDEX (RVI)',
    units: 'RVI (dimensionless)',
    min: 0,
    max: 1,
    palette: [
      'a6611a',
      'dfc27d',
      'f5f5f5',
      '80cdc1',
      '018571'
    ],
    description: 'Radar-based vegetation indicator derived from Sentinel-1 VV and VH backscatter.'
  },

  'Sentinel-1 VV': {
    image: s1Annual.select('VV_dB'),
    title: 'SENTINEL-1 VV BACKSCATTER',
    units: 'Backscatter (dB)',
    min: -25,
    max: 0,
    palette: [
      '000000',
      '313695',
      '74add1',
      'ffffbf',
      'f46d43',
      'a50026'
    ],
    description: 'VV co-polarized radar backscatter. Values are expressed in decibels.'
  },

  'Sentinel-1 VH': {
    image: s1Annual.select('VH_dB'),
    title: 'SENTINEL-1 VH BACKSCATTER',
    units: 'Backscatter (dB)',
    min: -35,
    max: -5,
    palette: [
      '000000',
      '313695',
      '74add1',
      'ffffbf',
      'f46d43',
      'a50026'
    ],
    description: 'VH cross-polarized radar backscatter. Values are expressed in decibels.'
  },

  'VH/VV dB': {
    image: s1Annual.select('VH_VV_dB'),
    title: 'SENTINEL-1 VH/VV BACKSCATTER RATIO',
    units: 'VH/VV (dB)',
    min: -20,
    max: 0,
    palette: [
      '313695',
      '74add1',
      'ffffbf',
      'f46d43',
      'a50026'
    ],
    description: 'Difference between VH and VV backscatter expressed in decibels.'
  },

  'VV/VH ratio': {
    image: s1Annual.select('VV_VH_ratio'),
    title: 'SENTINEL-1 VV/VH RATIO',
    units: 'VV/VH (dimensionless)',
    min: 0,
    max: 30,
    palette: [
      '313695',
      '74add1',
      'ffffbf',
      'f46d43',
      'a50026'
    ],
    description: 'Ratio of VV to VH linear backscatter.'
  },

  'VH/VV ratio': {
    image: s1Annual.select('VH_VV_ratio'),
    title: 'SENTINEL-1 VH/VV RATIO',
    units: 'VH/VV (dimensionless)',
    min: 0,
    max: 1,
    palette: [
      '313695',
      '74add1',
      'ffffbf',
      'f46d43',
      'a50026'
    ],
    description: 'Ratio of VH to VV linear backscatter.'
  },

  'Annual rainfall': {
    image: rainfallAnnual.select('Annual_Rainfall_mm'),
    title: 'ANNUAL RAINFALL DISTRIBUTION',
    units: 'Rainfall (mm/year)',
    min: 400,
    max: 1200,
    palette: [
      'fff7ec',
      'fdd49e',
      'fc8d59',
      'd7301f',
      '7f0000'
    ],
    description: 'Spatial distribution of accumulated annual rainfall from CHIRPS.'
  },

  'Mean temperature': {
    image: temperatureAnnual.select('Tmean_C'),
    title: 'MEAN ANNUAL AIR TEMPERATURE',
    units: 'Temperature (°C)',
    min: 18,
    max: 30,
    palette: [
      '313695',
      '74add1',
      'ffffbf',
      'f46d43',
      'a50026'
    ],
    description: 'Mean 2-m air temperature from ERA5-Land daily aggregated data.'
  },

  'Clear observations': {
    image: s2Annual.select('CLEAR_COUNT'),
    title: 'SENTINEL-2 CLEAR OBSERVATION COUNT',
    units: 'Number of observations',
    min: 0,
    max: 15,
    palette: [
      'd73027',
      'fee08b',
      '1a9850'
    ],
    description: 'Number of valid clear Sentinel-2 observations contributing to the annual composite.'
  },

  'True colour': {
    image: s2Annual,
    title: 'SENTINEL-2 TRUE COLOUR COMPOSITE',
    units: 'Reflectance',
    min: 0.02,
    max: 0.30,
    bands: ['B4', 'B3', 'B2'],
    gamma: 1.2,
    description: 'Natural colour view: red, green and blue bands.'
  },

  'False colour': {
    image: s2Annual,
    title: 'SENTINEL-2 FALSE COLOUR COMPOSITE',
    units: 'Reflectance',
    min: 0.02,
    max: 0.40,
    bands: ['B8', 'B4', 'B3'],
    gamma: 1.2,
    description: 'False colour view: near infrared, red and green bands.'
  }

};


// ---------------------------------------------------------------------------
// 16.2 CREATE PRESENTATION PANEL
// ---------------------------------------------------------------------------

var presentationPanel = ui.Panel({
  style: {
    position: 'top-left',
    width: '340px',
    padding: '10px',
    backgroundColor: 'white'
  }
});

var mainHeading = ui.Label({
  value: 'AGE 418 | SATELLITE AND CLIMATE ANALYSIS',
  style: {
    fontWeight: 'bold',
    fontSize: '14px',
    color: '#17365D',
    margin: '0 0 5px 0'
  }
});

var studyHeading = ui.Label({
  value: 'Kondoa and Bahi Districts, Dodoma, Tanzania',
  style: {
    fontSize: '11px',
    color: '#555555',
    margin: '0 0 10px 0'
  }
});

var mapTitle = ui.Label({
  value: 'MAP TITLE',
  style: {
    fontWeight: 'bold',
    fontSize: '13px',
    color: '#17365D',
    whiteSpace: 'pre-wrap',
    margin: '8px 0'
  }
});

var mapDescription = ui.Label({
  value: '',
  style: {
    fontSize: '11px',
    color: '#444444',
    whiteSpace: 'pre-wrap',
    margin: '5px 0 10px 0'
  }
});

var viewSelector = ui.Select({
  items: Object.keys(mapViews),
  placeholder: 'Select an index or map view',
  value: 'NDVI',
  style: {
    stretch: 'horizontal',
    margin: '5px 0 10px 0'
  }
});

var legendHeading = ui.Label({
  value: 'MAP LEGEND',
  style: {
    fontWeight: 'bold',
    fontSize: '12px',
    color: '#17365D',
    margin: '8px 0 5px 0'
  }
});

var legendUnits = ui.Label({
  value: '',
  style: {
    fontSize: '11px',
    color: '#555555',
    margin: '0 0 5px 0'
  }
});

var legendBar = ui.Thumbnail({
  image: ee.Image.pixelLonLat().select('longitude'),
  params: {
    bbox: [0, 0, 1, 0.1],
    dimensions: '280x16',
    min: 0,
    max: 1,
    palette: ['a6611a', 'dfc27d', 'f5f5f5', '80cdc1', '018571']
  },
  style: {
    stretch: 'horizontal',
    height: '16px',
    margin: '0'
  }
});

var legendMinimum = ui.Label({
  value: '',
  style: {
    fontSize: '10px',
    color: '#444444'
  }
});

var legendMaximum = ui.Label({
  value: '',
  style: {
    fontSize: '10px',
    color: '#444444',
    textAlign: 'right',
    stretch: 'horizontal'
  }
});

var legendValues = ui.Panel({
  widgets: [legendMinimum, legendMaximum],
  layout: ui.Panel.Layout.flow('horizontal'),
  style: {
    stretch: 'horizontal'
  }
});

var scaleNote = ui.Label({
  value: 'Map scale: use the scale bar displayed on the map.',
  style: {
    fontSize: '10px',
    color: '#555555',
    margin: '8px 0'
  }
});

var sourceNote = ui.Label({
  value: 'Sources: Sentinel-1, Sentinel-2, CHIRPS and ERA5-Land.',
  style: {
    fontSize: '10px',
    color: '#555555',
    margin: '5px 0'
  }
});

presentationPanel.add(mainHeading);
presentationPanel.add(studyHeading);
presentationPanel.add(ui.Label('SELECT MAP VIEW', {
  fontWeight: 'bold',
  fontSize: '11px'
}));
presentationPanel.add(viewSelector);
presentationPanel.add(mapTitle);
presentationPanel.add(mapDescription);
presentationPanel.add(legendHeading);
presentationPanel.add(legendUnits);
presentationPanel.add(legendBar);
presentationPanel.add(legendValues);
presentationPanel.add(scaleNote);
presentationPanel.add(sourceNote);


// ---------------------------------------------------------------------------
// 16.3 UPDATE MAP WHEN A VIEW IS SELECTED
// ---------------------------------------------------------------------------

function updatePresentation(viewName) {

  var view = mapViews[viewName];

  var visualization;

  if (view.bands) {

    visualization = {
      bands: view.bands,
      min: view.min,
      max: view.max,
      gamma: view.gamma
    };

  } else {

    visualization = {
      min: view.min,
      max: view.max,
      palette: view.palette
    };

  }

  // Clear previous raster and redraw selected view and district boundaries.

  Map.layers().reset([]);

  Map.addLayer(
    view.image,
    visualization,
    view.title,
    true
  );

  Map.addLayer(
    districtBoundaryImage,
    {
      min: 0,
      max: 1,
      palette: ['000000']
    },
    'District boundaries',
    true
  );

  // Update title and description.

  mapTitle.setValue(view.title + ' | ' + MAP_YEAR);

  mapDescription.setValue(view.description);

  // Update legend units.

  legendUnits.setValue(view.units);

  // For RGB composites, show an explanatory note instead of a single-band legend.

  if (view.bands) {

    legendBar.setShown(false);
    legendValues.setShown(false);

    legendUnits.setValue(
      'RGB composite: ' + view.bands.join(', ')
    );

  } else {

    legendBar.setShown(true);
    legendValues.setShown(true);

    legendMinimum.setValue(String(view.min));
    legendMaximum.setValue(String(view.max));

    // Update the gradient colour palette.

    legendBar.setParams({
      bbox: [0, 0, 1, 0.1],
      dimensions: '280x16',
      min: 0,
      max: 1,
      palette: view.palette
    });

  }

}


// ---------------------------------------------------------------------------
// 16.4 INITIALISE THE PRESENTATION PANEL
// ---------------------------------------------------------------------------

viewSelector.onChange(updatePresentation);

Map.add(presentationPanel);

updatePresentation('NDVI');

print('MAP PRESENTATION PANEL READY');
print('Use the dropdown menu on the map to select different indices and views.');
print('The title and legend will update automatically.');
