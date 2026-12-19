Make sure to include maize frequency map



Disclaimer: I am not very familiar with this subject matter, or with using any of the
            Python libraries. I used AI to help me, so there might be some mistakes.


Included are the files that I used to generate the Local Bivariate Maps. If you want
anything related to insurance please reach out to Parker

I made a C++ version of bivariate_morans_i.py that runs 2.5x times faster. If you
REALLY want it I can give it to you, but its a little hard to get running.

I also used ArcGIS pro to help with viewing and modifying the .tif files. I would
recommend downloading it or something similar. I asked the GeoSpatial lab for help downloading.

List of files and their functions:
    climate_values.py       - Generates heatmaps of temperature and precipitation
    ndvi_thermal_map.py     - Computes NDVI, uses landsat7
    ndvi_thermal_map_L8.py  - Computes NDVI, uses landsat8
    bivariate_morans_i.py   - given an input tif, computes local bivariate morans i between each layer
    disp_BV.py              - displays the computed BV
    

Required Packages
    numpy rasterio numba matplotlib earthengine-api pandas geemap

    I recommend you create a virtual environment and install them using "pip install"


Instructions:

1. If you haven't already, set everything up. Create a python virtual environment and install
    the necessary packages. Go to Google Earth Engine, and create an account. Find its ID and
    put it into config.py. Also change the Bounding Box variable to match your area of interest.

2. climate_values.py - This generates a heatmap .tif for temperature and precipitation. Just
    modify the year/month values, and change the names to whatever you want before running it.
    Values are mm and C.

3. ndvi_thermal_map_L8.py - This computes the NDVI over the specified period. Different years 
    have different landsat availability. If you don't get good data, look up which landsat is
    available when and ask AI to help you change the file as needed.
    IMPORTANT: This takes a LONG time to run because downloading GBs upon GBs of data is slow.
    Because of this, I made it run off of GEE's servers. https://code.earthengine.google.com/tasks
    will show you the completion, and let you cancel it if needed. It will save somewhere in the
    google drive associate with the GEE project. This can generate suprisingly large files,
    so please make sure you have space in your drive before you run this.

    If the bounding area is too big it will split the files into 2 or more. You will need to merge
    them in ArcGIS or a similar program.

    If you want to use the maize_frequency_mask you have to upload it to GEE first. You can mask afterwords.
    If you are having trouble running it reach out to Parker or ask AI to remove that part.

    The bands are supposed to go mean_ndvi, mean_lst, precip_mm, ndvi_count, lst_count, but its never worked well.
    The precipitation band doesn't show up and the count bands (which are supposed to indicate how many valid pictures,
    or pictures without clouds there are) have never matched correctly. Feel free to fix it.

4. bivariate_morans_i.py - Before running this, take whatever 2 bands you want to compare and combine them into
    a tif with 2 bands.
    
5. disp_BV.py 
    Makes a png to display the BV. This lets you change titles/format without running bivariate_morans_i.py again.

