"""Settings for the snow forecast pipeline. Edit freely."""

# ECMWF open data: "0p1" (~9 km, published ~2h after 0p25) or "0p25" (~25 km)
RESOLUTION = "0p1"
FALLBACK_RESOLUTION = "0p25"
SOURCE = "ecmwf"  # or "aws", "azure", "google" (mirrors)

# Use MeteoSwiss ICON-CH1/CH2 precipitation for the first days where available (see regional.py)
USE_REGIONAL_MODELS = True

MAX_DAYS = 10  # how many forecast days to render
STEP_HOURS = 6  # time resolution used to split precipitation into snow and rain

# --- downscaling onto the high-resolution terrain (see terrain.py)
DEM_BBOX = (4.0, 43.0, 17.0, 49.0)
DEM_RES = 0.005  # degrees (~500 m)
# Snow falls this far below the 0 °C level; the snow/rain mix spans SNOWLINE_WIDTH around it
SNOWLINE_BELOW_FREEZING = 300.0  # m
SNOWLINE_WIDTH = 200.0  # m
# Extra precipitation per 1000 m the real terrain sticks out above the smoothed model terrain
OROGRAPHIC_GAIN = 0.4
# Snow-to-liquid ratio rises from SNOW_RATIO at the snow line to SNOW_RATIO_HIGH 1500 m above it
SNOW_RATIO_HIGH = 15.0

# Snow-to-liquid ratio: 1 mm of water -> SNOW_RATIO/10 cm of snow (10:1 is the classic rule)
SNOW_RATIO = 10.0
# Density used to turn snow depth (water equivalent) into centimetres on the ground
SNOWPACK_DENSITY = 300.0  # kg/m3

# Outer crop for the download processing (lon_min, lat_min, lon_max, lat_max)
CROP = (4.5, 43.0, 17.0, 49.0)

REGIONS = {
    "alps": {"name": "Alps", "bbox": (5.0, 43.6, 16.5, 48.4)},
    "west": {"name": "Western Alps", "bbox": (5.4, 44.0, 9.6, 46.8)},
    "central": {"name": "Central Alps", "bbox": (8.8, 45.6, 13.0, 47.7)},
    "north": {"name": "Tyrol & Bavaria", "bbox": (10.0, 46.5, 13.8, 48.2)},
}

# Reference points drawn on the maps (shown when inside the region)
PLACES = [
    ("Torino", 7.686, 45.070),
    ("Sestriere", 6.878, 44.957),
    ("Briançon", 6.643, 44.899),
    ("Cervinia", 7.631, 45.934),
    ("Courmayeur", 6.970, 45.792),
    ("Chamonix", 6.869, 45.924),
    ("Zermatt", 7.749, 46.020),
    ("Andermatt", 8.594, 46.636),
    ("St. Moritz", 9.838, 46.498),
    ("Livigno", 10.135, 46.538),
    ("Bormio", 10.371, 46.467),
    ("Schnalstal", 10.775, 46.756),
    ("Bolzano", 11.354, 46.498),
    ("Cortina", 12.136, 46.540),
    ("Innsbruck", 11.394, 47.269),
    ("Sölden", 11.007, 46.966),
    ("Garmisch", 11.095, 47.492),
    ("Kitzbühel", 12.392, 47.446),
    ("München", 11.576, 48.137),
    ("Milano", 9.190, 45.464),
    ("Grenoble", 5.724, 45.188),
    ("Zürich", 8.541, 47.377),
    ("Salzburg", 13.055, 47.809),
    ("Ljubljana", 14.506, 46.056),
]

# Only these labels are drawn on the big "Alps" overview (to avoid clutter)
OVERVIEW_PLACES = {"Torino", "Milano", "Grenoble", "Zürich", "München", "Innsbruck", "Salzburg",
                   "Bolzano", "Ljubljana", "Chamonix", "Zermatt", "St. Moritz", "Cortina", "Briançon"}
