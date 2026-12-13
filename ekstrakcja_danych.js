{\rtf1\ansi\ansicpg1252\cocoartf2822
\cocoatextscaling0\cocoaplatform0{\fonttbl\f0\fswiss\fcharset0 Helvetica;}
{\colortbl;\red255\green255\blue255;}
{\*\expandedcolortbl;;}
\paperw11900\paperh16840\margl1440\margr1440\vieww11520\viewh8400\viewkind0
\pard\tx720\tx1440\tx2160\tx2880\tx3600\tx4320\tx5040\tx5760\tx6480\tx7200\tx7920\tx8640\pardirnatural\partightenfactor0

\f0\fs24 \cf0 // Wyb\'f3r farmy\
var aoi = Zwartowo;\
var nazwaFarmy = 'Zwartowo';\
\
if (typeof aoi === 'undefined') print('Brak obrysu aoi');\
else \{\
  // Powi\uc0\u281 kszenie obrysu buforu o promie\u324  3,5 km\
  var targetAoi = (aoi instanceof ee.FeatureCollection) ? aoi.geometry() : aoi;\
  Map.centerObject(targetAoi, 13);\
  var gridArea = targetAoi.buffer(3500);\
\
  // Pobranie siatki MODIS LST\
  var modisSample = ee.ImageCollection('MODIS/061/MYD11A2')\
    .filterBounds(gridArea)\
    .first()\
    .select('LST_Day_1km');\
    \
  var proj = modisSample.projection();\
\
  // Generowanie wektorowej siatki pikseli MODIS\
  var uniqueId = ee.Image.random(42)\
    .reproject(proj)\
    .multiply(1000000)\
    .toInt();\
  \
  var pixelGrid = uniqueId.reduceToVectors(\{\
    geometry: gridArea,\
    crs: proj,\
    scale: proj.nominalScale(),\
    geometryType: 'polygon',\
    eightConnected: false,\
    maxPixels: 1e8\
  \});\
\
  // Maska wody JRC (>20)\
  var waterMask = ee.Image('JRC/GSW1_4/GlobalSurfaceWater')\
    .select('occurrence')\
    .gt(20)\
    .unmask(0);\
\
  // Obliczenie udzia\uc0\u322 u farmy PV oraz wody dla ka\u380 dego piksela z osobna\
  var scoredPixels = pixelGrid.map(function(pixel) \{\
    // Pole cz\uc0\u281 \u347 ci wsp\'f3lnej piksela i obrysu farmy podzielone przez pole ca\u322 ego piksela\
    var intersection = pixel.intersection(targetAoi, 1);\
    var pvFraction = intersection.area(1).divide(pixel.area(1));\
    \
    // \uc0\u346 rednia warto\u347 \u263  maski wody wewn\u261 trz piksela (0 = l\u261 d, 1 = woda)\
    var waterStats = waterMask.reduceRegion(\{\
      reducer: ee.Reducer.mean(),\
      geometry: pixel.geometry(),\
      scale: 30\
    \});\
    var waterFraction = ee.Number(waterStats.get('occurrence'));\
    \
    return pixel.set(\{\
      'pv_fraction': pvFraction,\
      'water_fraction': waterFraction\
    \});\
  \});\
\
  // Wyb\'f3r pikseli farmy PV (>=40%)\
  var pvThreshold = 0.40;\
  var purePvPixels = scoredPixels.filter(ee.Filter.gte('pv_fraction', pvThreshold));\
\
  // Strefa buforowa 1 km i pier\uc0\u347 cie\u324  t\u322 a 1-2 km liczone od zewn\u281 trznych kraw\u281 dzi wybranych pikseli PV\
  var pvPixelsGeom = purePvPixels.geometry();\
  var buffer1km = pvPixelsGeom.buffer(1000);\
  var buffer2km = pvPixelsGeom.buffer(2000);\
  var controlRing = buffer2km.difference(buffer1km);\
  \
  var allAoiBuffer1km = targetAoi.buffer(1000);\
  \
  // Wyb\'f3r pikseli t\uc0\u322 a (\u347 rodek w pier\u347 cieniu 1-2 km, 0% paneli, <5% wody)\
  var controlPixels = scoredPixels\
    .filter(ee.Filter.eq('pv_fraction', 0))\
    .filter(ee.Filter.lt('water_fraction', 0.05))\
    .map(function(p) \{\
      var center = p.geometry().centroid(1);\
      return p.set(\{\
        'in_ring': center.intersects(controlRing, 1),\
        'too_close_to_aoi': center.intersects(allAoiBuffer1km, 1)\
      \});\
    \})\
    .filter(ee.Filter.eq('in_ring', true))\
    .filter(ee.Filter.eq('too_close_to_aoi', false));\
\
  // Podgl\uc0\u261 d warstw na mapie\
  Map.addLayer(pixelGrid.style(\{color: 'gray', fillColor: '00000000', width: 1\}), \{\}, 'Siatka MODIS (wszystkie)');\
  Map.addLayer(purePvPixels.style(\{color: 'red', fillColor: 'ff000044', width: 2.5\}), \{\}, 'Farma PV (>= 50%)');\
  Map.addLayer(controlPixels.style(\{color: 'blue', fillColor: '0000ff33', width: 2\}), \{\}, 'T\uc0\u322 o kontrolne (1-2 km)');\
\
  print('Liczba wybranych pikseli PV:', purePvPixels.size());\
  print('Liczba wybranych pikseli t\uc0\u322 a:', controlPixels.size());\
  \
  // LST\
  \
  function prepModisLST(img) \{\
    // Przeliczenie z Kelvin\'f3w na stopnie Celsjusza: (warto\uc0\u347 \u263  * 0.02) - 273.15\
    var lstDay = img.select('LST_Day_1km').multiply(0.02).subtract(273.15).rename('LST_Day');\
    var lstNight = img.select('LST_Night_1km').multiply(0.02).subtract(273.15).rename('LST_Night');\
    \
    // Kontrola jako\uc0\u347 ci (QC): bity 0-1 r\'f3wne 0 oznaczaj\u261  czysty piksel bez chmur\
    var qcDay = img.select('QC_Day').bitwiseAnd(3).eq(0);\
    var qcNight = img.select('QC_Night').bitwiseAnd(3).eq(0);\
    \
    // Obraz z na\uc0\u322 o\u380 onymi maskami chmur i oryginaln\u261  dat\u261  wykonania\
    return lstDay.updateMask(qcDay)\
      .addBands(lstNight.updateMask(qcNight))\
      .copyProperties(img, ['system:time_start']);\
  \}\
\
  // Pobranie i przetworzenie ca\uc0\u322 ej serii czasowej MODIS Aqua\
  var modisCollection = ee.ImageCollection('MODIS/061/MYD11A2')\
    .filterDate('2015-01-01', '2026-12-31')\
    .filterBounds(gridArea)\
    .map(prepModisLST);\
\
  print('Liczba zdj\uc0\u281 \u263  MODIS w kolekcji (2015-2026):', modisCollection.size());\
  \
  var pvGeom = purePvPixels.geometry();\
  var bgGeom = controlPixels.geometry();\
\
  // Tabela z dat\uc0\u261  i 4 \u347 rednimi temperaturami\
  var timeSeriesTable = modisCollection.map(function(img) \{\
    var pvStats = img.reduceRegion(\{\
      reducer: ee.Reducer.mean(),\
      geometry: pvGeom,\
      scale: proj.nominalScale(),\
      crs: proj\
    \});\
    \
    var bgStats = img.reduceRegion(\{\
      reducer: ee.Reducer.mean(),\
      geometry: bgGeom,\
      scale: proj.nominalScale(),\
      crs: proj\
    \});\
    \
    return ee.Feature(null, \{\
      'date': img.date().format('YYYY-MM-dd'),\
      'year': img.date().get('year'),\
      'month': img.date().get('month'),\
      'LST_Day_PV': pvStats.get('LST_Day'),\
      'LST_Day_Bg': bgStats.get('LST_Day'),\
      'LST_Night_PV': pvStats.get('LST_Night'),\
      'LST_Night_Bg': bgStats.get('LST_Night')\
    \});\
  \});\
\
  // ALBEDO\
  \
  function prepModisAlbedo(img) \{\
    // Przeliczenie albedo (skala 0.001 -> zakres od 0.0 do 1.0)\
    var bsa = img.select('Albedo_BSA_shortwave').multiply(0.001).rename('Albedo_BSA');\
    var wsa = img.select('Albedo_WSA_shortwave').multiply(0.001).rename('Albedo_WSA');\
    \
    // Kontrola jako\uc0\u347 ci (0 = pe\u322 na inwersja BRDF bez chmur)\
    var qc = img.select('BRDF_Albedo_Band_Mandatory_Quality_shortwave').eq(0);\
    \
    return bsa.addBands(wsa)\
      .updateMask(qc)\
      .copyProperties(img, ['system:time_start']);\
  \}\
\
  var albedoCollection = ee.ImageCollection('MODIS/061/MCD43A3')\
    .filterDate('2015-01-01', '2026-12-31')\
    .filterBounds(gridArea)\
    .map(prepModisAlbedo);\
\
  // Tabela z dat\uc0\u261  i 4 \u347 rednimi warto\u347 ciami albedo (BSA i WSA)\
  var timeSeriesAlbedo = albedoCollection.map(function(img) \{\
    var pvStats = img.reduceRegion(\{\
      reducer: ee.Reducer.mean(),\
      geometry: pvGeom,\
      scale: 500\
    \});\
    \
    var bgStats = img.reduceRegion(\{\
      reducer: ee.Reducer.mean(),\
      geometry: bgGeom,\
      scale: 500\
    \});\
    \
    return ee.Feature(null, \{\
      'date': img.date().format('YYYY-MM-dd'),\
      'year': img.date().get('year'),\
      'month': img.date().get('month'),\
      'Albedo_BSA_PV': pvStats.get('Albedo_BSA'),\
      'Albedo_BSA_Bg': bgStats.get('Albedo_BSA'),\
      'Albedo_WSA_PV': pvStats.get('Albedo_WSA'),\
      'Albedo_WSA_Bg': bgStats.get('Albedo_WSA')\
    \});\
  \});\
\
  // EVI\
  \
  function prepModisEVI(img) \{\
    // Przeliczenie EVI (skala 0.0001)\
    var evi = img.select('EVI').multiply(0.0001).rename('EVI');\
    \
    // Kontrola jako\uc0\u347 ci (SummaryQA == 0 oznacza brak chmur, cieni i \u347 niegu)\
    var qc = img.select('SummaryQA').eq(0);\
    \
    return evi.updateMask(qc)\
      .copyProperties(img, ['system:time_start']);\
  \}\
\
  var eviCollection = ee.ImageCollection('MODIS/061/MOD13Q1')\
    .filterDate('2015-01-01', '2026-12-31')\
    .filterBounds(gridArea)\
    .map(prepModisEVI);\
\
  // Tabela z dat\uc0\u261  i 2 \u347 rednimi warto\u347 ciami EVI\
  var timeSeriesEVI = eviCollection.map(function(img) \{\
    var pvStats = img.reduceRegion(\{\
      reducer: ee.Reducer.mean(),\
      geometry: pvGeom,\
      scale: 250\
    \});\
    \
    var bgStats = img.reduceRegion(\{\
      reducer: ee.Reducer.mean(),\
      geometry: bgGeom,\
      scale: 250\
    \});\
    \
    return ee.Feature(null, \{\
      'date': img.date().format('YYYY-MM-dd'),\
      'year': img.date().get('year'),\
      'month': img.date().get('month'),\
      'EVI_PV': pvStats.get('EVI'),\
      'EVI_Bg': bgStats.get('EVI')\
    \});\
  \});\
\
  // Eksport\
  Export.table.toDrive(\{\
    collection: timeSeriesTable,\
    description: 'MODIS_LST_' + nazwaFarmy,\
    fileFormat: 'CSV',\
    selectors: ['date', 'year', 'month', 'LST_Day_PV', 'LST_Day_Bg', 'LST_Night_PV', 'LST_Night_Bg']\
  \});\
\
  Export.table.toDrive(\{\
    collection: timeSeriesAlbedo,\
    description: 'MODIS_Albedo_' + nazwaFarmy,\
    fileFormat: 'CSV',\
    selectors: ['date', 'year', 'month', 'Albedo_BSA_PV', 'Albedo_BSA_Bg', 'Albedo_WSA_PV', 'Albedo_WSA_Bg']\
  \});\
\
  Export.table.toDrive(\{\
    collection: timeSeriesEVI,\
    description: 'MODIS_EVI_' + nazwaFarmy,\
    fileFormat: 'CSV',\
    selectors: ['date', 'year', 'month', 'EVI_PV', 'EVI_Bg']\
  \});\
\
  print('Gotowy do zapisu');\
  Export.table.toAsset(\{\
    collection: ee.FeatureCollection([ee.Feature(targetAoi, \{nazwa: nazwaFarmy\})]),\
    description: 'Eksport_Obrysu_' + nazwaFarmy,\
    assetId: 'Obrys_PV_' + nazwaFarmy\
  \});\
\}\
}