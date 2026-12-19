import ee
from config import PROJECT_ID, BBOX_COORDS

# ============================================================
# SETTINGS
# ============================================================

FREQUENCY_MASK_ASSET = (
    "projects/find-cpis/assets/Maize_Map_2019"
)

OUTPUT_FOLDER = "Mexico_Corn_2019" # Google Drive Folder

YEAR = 2019
START_MONTH = 8
END_MONTH = 8

BOUNDS = BBOX_COORDS

# Landsat 8 Collection 2, Tier 1, Level 2
LANDSAT_COLLECTION = "LANDSAT/LC08/C02/T1_L2"

# Pixel scale in meters. 30m is the pixel resolution. I would recommend doing multiples
#    of 30 to make things scale nice. Increasing this makes it run faster.
EXPORT_SCALE = 30


# ============================================================
# INITIALIZE EARTH ENGINE
# ============================================================

ee.Authenticate()
ee.Initialize(project=PROJECT_ID)


# ============================================================
# STUDY AREA AND FREQUENCY MASK
# ============================================================

roi = ee.Geometry.Rectangle(BOUNDS)

frequency_raster = ee.Image(FREQUENCY_MASK_ASSET)

corn_mask = frequency_raster.select([0]).gt(0)


# ============================================================
# LOAD LANDSAT 8 SCENES
# ============================================================

start_date = ee.Date.fromYMD(
    YEAR, START_MONTH, 1
)

end_date = ee.Date.fromYMD(
    YEAR, END_MONTH, 1
).advance(1, "month")

all_scenes = (
    ee.ImageCollection(LANDSAT_COLLECTION)
    .filterBounds(roi)
    .filterDate(start_date, end_date)
)

# Only use scenes containing surface temperature.
landsat = all_scenes.filter(
    ee.Filter.eq("PROCESSING_LEVEL", "L2SP")
)

print(
    "All Landsat 8 scenes:",
    all_scenes.size().getInfo()
)

print(
    "Scenes with surface temperature:",
    landsat.size().getInfo()
)

if landsat.size().getInfo() == 0:
    raise RuntimeError(
        "No Landsat 8 L2SP scenes found."
    )


# ============================================================
# MASK CLOUDS AND CALCULATE NDVI / TEMPERATURE
# ============================================================

def prepare_landsat(image):

    qa = image.select("QA_PIXEL")

    # QA_PIXEL bits:
    # 0 = fill
    # 1 = dilated cloud
    # 2 = cirrus
    # 3 = cloud
    # 4 = cloud shadow
    # 5 = snow

    clear = (
        qa.bitwiseAnd(1 << 0).eq(0)
        .And(qa.bitwiseAnd(1 << 1).eq(0))
        .And(qa.bitwiseAnd(1 << 2).eq(0))
        .And(qa.bitwiseAnd(1 << 3).eq(0))
        .And(qa.bitwiseAnd(1 << 4).eq(0))
        .And(qa.bitwiseAnd(1 << 5).eq(0))
    )

    # Exclude saturated pixels.
    clear = clear.And(
        image.select("QA_RADSAT").eq(0)
    )

    # Landsat 8 surface reflectance:
    # Red = SR_B4
    # Near infrared = SR_B5

    red = (
        image.select("SR_B4")
        .multiply(0.0000275)
        .add(-0.2)
        .rename("RED")
    )

    nir = (
        image.select("SR_B5")
        .multiply(0.0000275)
        .add(-0.2)
        .rename("NIR")
    )

    ndvi = (
        nir.addBands(red)
        .normalizedDifference(["NIR", "RED"])
        .rename("NDVI")
    )

    # Landsat 8 surface temperature:
    # ST_B10 * 0.00341802 + 149.0 = Kelvin

    st_dn = image.select("ST_B10")

    # Mask fill pixels before scaling.
    valid_st = st_dn.gt(0)

    lst_c = (
        st_dn
        .multiply(0.00341802)
        .add(149.0)
        .subtract(273.15)
        .updateMask(valid_st)
        .rename("LST_C")
    )

    return (
        ndvi.addBands(lst_c)
        .updateMask(clear)
        .copyProperties(
            image,
            ["system:time_start", "system:index"]
        )
    )


processed = landsat.map(prepare_landsat)


# ============================================================
# SEASONAL MEANS AND OBSERVATION COUNTS
# ============================================================

mean_ndvi = (
    processed.select("NDVI")
    .mean()
    .rename("Mean_NDVI")
)

mean_lst = (
    processed.select("LST_C")
    .mean()
    .rename("Mean_LST_C")
)

ndvi_count = (
    processed.select("NDVI")
    .count()
    .rename("NDVI_Observations")
)

lst_count = (
    processed.select("LST_C")
    .count()
    .rename("LST_Observations")
)

# ============================================================
# SEASONAL PRECIPITATION: ERA5-LAND
# ============================================================

precip_collection = (
    ee.ImageCollection("ECMWF/ERA5_LAND/MONTHLY_AGGR")
    .filterDate(start_date, end_date)
    .select("total_precipitation_sum")
)

# Monthly total precipitation is in meters.
# Sum the monthly totals and convert meters to millimeters.
precip_mm = (
    precip_collection
    .sum()
    .multiply(1000)
    .rename("Precipitation_mm")
)

print(
    "Precipitation months:",
    precip_collection.size().getInfo()
)


# ============================================================
# APPLY FREQUENCY MASK
# ============================================================

output = (
    mean_ndvi
    .addBands(mean_lst)
    .addBands(precip_mm)
    .addBands(ndvi_count)
    .addBands(lst_count)
    .updateMask(corn_mask)
    .clip(roi)
    .toFloat()
)


# ============================================================
# EXPORT MULTIBAND GEOTIFF
# ============================================================

task = ee.batch.Export.image.toDrive(
    image=output,
    description="Mexico_Corn_August_2019_Landsat8_Precipitation",
    folder=OUTPUT_FOLDER,
    fileNamePrefix="Mexico_Corn_August_2019_Landsat8_Precipitation",
    region=roi,
    scale=EXPORT_SCALE,
    maxPixels=1e13,
    fileFormat="GeoTIFF"
)

task.start()

print("Export task started.")
print("Check Earth Engine Tasks for status.")
print("Output folder:", OUTPUT_FOLDER)
