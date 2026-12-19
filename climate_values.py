import os
import ee
import geemap

from config import PROJECT_ID, BBOX_COORDS

# Settings
start_year = 2011
end_year = 2011

start_month = 8
end_month = 8

output_dir = os.path.abspath('temp_rain')

rain = 'Central_Mexico_Aug_Rain_1km_2011.tif'
temp = 'Central_Mexico_Aug_MeanMaxTemp_1km_2011.tif'


# 1. Initialize
try:
    ee.Initialize(project=PROJECT_ID)
except Exception:
    ee.Authenticate()
    ee.Initialize(project=PROJECT_ID)

# 2. Define Area & Parameters
central_mexico = ee.Geometry.Rectangle(BBOX_COORDS)


# 3. Filter Daymet V4
daymet = (
    ee.ImageCollection('NASA/ORNL/DAYMET_V4')
    .filterBounds(central_mexico)
    .filter(ee.Filter.calendarRange(start_year, end_year, 'year'))
    .filter(ee.Filter.calendarRange(start_month, end_month, 'month'))
)

# 4. Compute Metrics
max_temp = (
    daymet.select('tmax')
    .reduce(ee.Reducer.mean())
    .clip(central_mexico)
    .rename('tmax_mean')
)

years = ee.List.sequence(start_year, end_year)


def get_seasonal_rain(y):
    y = ee.Number(y)
    sum_prcp = (
        daymet.filter(ee.Filter.calendarRange(y, y, 'year'))
        .select('prcp')
        .reduce(ee.Reducer.sum())
    )
    return sum_prcp.set('year', y)


annual_rain = ee.ImageCollection(years.map(get_seasonal_rain))
avg_rain = (
    annual_rain.reduce(ee.Reducer.mean())
    .clip(central_mexico)
    .rename('prcp_mean_total')
)

# 5. Download directly to local disk (ArcGIS-ready GeoTIFF)
os.makedirs(output_dir, exist_ok=True)

output_rain = os.path.join(
    output_dir,
    rain
)

output_temp = os.path.join(
    output_dir,
    temp
)

geemap.ee_export_image(
    avg_rain,
    filename=output_rain,
    scale=1000,
    region=central_mexico,
    crs='EPSG:4326',
    file_per_band=False,
)

geemap.ee_export_image(
    max_temp,
    filename=output_temp,
    scale=1000,
    region=central_mexico,
    crs='EPSG:4326',
    file_per_band=False,
)

print('Download complete')