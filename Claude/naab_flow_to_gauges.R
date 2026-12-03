# =====================================================================================
#  Naab catchment (down to the gauge Heitzenhofen):
#  which CERRA cells lie on a "relevant" river, and how far (along the river) is each
#  cell from the gauges?
# =====================================================================================
#
#  WHAT THIS SCRIPT DOES (overview)
#  --------------------------------
#   1. Size threshold for rivers = the smallest gauge catchment in the Naab system
#      (Lohma / Zottbach, ~100 km2). A river segment is "relevant" if at least that much
#      area drains into it.
#   2. Keep only the relevant river segments (HydroRIVERS) inside the Heitzenhofen catchment.
#   3. For every CERRA cell (5.5 km x 5.5 km square): indicator 1/0 = "a relevant river
#      crosses this square" (red) or not (black).
#   4. For every cell: find the closest point on a relevant river ("anchor point") and
#      follow the river downstream from there to the FIRST gauge it reaches
#      (e.g. Erbendorf, not Heitzenhofen, if the water passes Erbendorf first).
#      Store which gauge that is and the distance along the river.
#   5. Figure 1: map of the cells (red/black) with the relevant rivers.
#   6. Figure 2: "flow graph" of the gauges (A -> B means: water from A flows to B next),
#      with the river distance between connected gauges written on the arrows.
#   7. Figure 3 (one map per gauge): only the cells of that gauge's catchment,
#      red/black, and for each cell the river distance to THAT gauge.
#
#  INPUT FILES (folder Data/)
#   - Naab_Heitzenhofen__Isar_bis_Landau_Praktikum_v3.gpkg   gauges + catchment polygons
#   - Heitzenhofen_Naab_14008006_CERRA_cells_3hourly_1990_2026.nc   CERRA cell grid
#   - HydroRIVERS_v10_eu_shp/HydroRIVERS_v10_eu.shp          river network of Europe
#
#  OUTPUT (folder Claude/)
#   - naab_cells_next_gauge.csv     one row per cell (222): river indicator, next gauge, distance
#   - naab_cells_per_gauge.csv      one row per (gauge, cell in that gauge's catchment)
#   - naab_gauge_edges.csv          the gauge flow graph: from, to, river distance
#   - figures/flow_to_gauges/01_cells_mainrivers.png/.pdf
#   - figures/flow_to_gauges/02_gauge_flow_graph.png/.pdf
#   - figures/flow_to_gauges/03_per_gauge/<nr>_<gauge>.png   and 03_per_gauge_all.pdf
#
#  HOW TO RUN: open the project in RStudio and source this file, or from the project
#  folder in a terminal:   Rscript --vanilla Claude/naab_flow_to_gauges.R
#
# -------------------------------------------------------------------------------------
#  SHORT GLOSSARY FOR READERS WHO HAVE NOT USED THESE PACKAGES
# -------------------------------------------------------------------------------------
#  |>        The "pipe": x |> f(y) is the same as f(x, y). Lets you write a chain of
#            steps from left to right instead of nesting brackets f(g(h(x))).
#
#  sf        "simple features" = the standard R package for maps / geometries.
#            An sf object is an ordinary data frame with one extra column "geometry"
#            that holds a point, line or polygon for every row.
#            All sf functions start with st_ ("spatial type").
#
#  CRS       Coordinate reference system: how the numbers in a geometry are to be read.
#            - EPSG:4326 = longitude/latitude in degrees (good for maps, bad for metres).
#            - CERRA LCC = the "Lambert conformal conic" projection CERRA is computed on.
#              Coordinates there are in METRES on a flat plane, and the CERRA cells are
#              exact 5500 m x 5500 m squares. We do all distance / area work in this CRS.
#
#  dplyr     Package for data frame manipulation. Functions used here:
#            filter(df, cond)      keep rows where cond is TRUE
#            mutate(df, new = ...) add / change columns
#            arrange(df, col)      sort rows
#            left_join(a, b, by)   add the columns of b to a, matching on the key "by"
#            group_by + mutate/summarise   do a calculation separately per group
#
#  ggplot2   Plotting package. A plot is built by adding layers with "+":
#            ggplot() + geom_sf(...) + geom_point(...) + labs(...) + theme(...)
#            geom_sf draws sf geometries, geom_point points, geom_text text,
#            geom_segment lines/arrows, geom_label text in a box.
#            aes(x = , y = , colour = ) maps data columns to visual properties.
#
#  HydroRIVERS (river data): every row = one river SEGMENT (a piece of river between two
#            confluences). Important columns:
#            HYRIV_ID    id of the segment
#            NEXT_DOWN   id of the segment the water flows into next (0 = sea / end)
#            UPLAND_SKM  upstream area in km2 at the downstream end of the segment
#                        (= how much land drains into it -> our measure of river size)
#            The line of every segment is stored in flow direction (upstream -> downstream):
#            its LAST point is the FIRST point of the NEXT_DOWN segment (checked: 100 %).
# =====================================================================================


# -------------------------------------------------------------------------------------
# 0. SETUP
# -------------------------------------------------------------------------------------
source("renv/activate.R")          # use the project's package library (renv)

suppressPackageStartupMessages({   # load packages without printing their start-up notes
  library(sf)        # geometries: read, reproject, intersect, measure
  library(dplyr)     # data frame manipulation
  library(ggplot2)   # plots
  library(ggrepel)   # text labels that push each other away so they do not overlap
  library(scales)    # number formatting (comma) and colour palettes (hue_pal)
  library(cowplot)   # arrange several ggplot objects into one figure
  library(ncdf4)     # read NetCDF files (the CERRA file)
})

# sf can compute on a sphere (package "s2") or on a flat plane. We switch the sphere off:
# all real calculations are done in the flat CERRA projection anyway.
sf_use_s2(FALSE)

gpkg_file <- "Data/Naab_Heitzenhofen__Isar_bis_Landau_Praktikum_v3.gpkg"
nc_file   <- "Data/Heitzenhofen_Naab_14008006_CERRA_cells_3hourly_1990_2026.nc"
hr_file   <- "Data/HydroRIVERS_v10_eu_shp/HydroRIVERS_v10_eu.shp"

out_dir   <- "Claude/figures/flow_to_gauges"
gauge_dir <- file.path(out_dir, "03_per_gauge")
dir.create(gauge_dir, showWarnings = FALSE, recursive = TRUE)  # create folders if missing

step_m <- 50   # we will put a point every 50 m along every river (see section 4)

# Small helper: station keys look like "Amberg_14604002". sub() replaces the pattern
# "_ followed by digits at the end" ( "_[0-9]+$" ) with nothing -> "Amberg".
short_name <- function(key) sub("_[0-9]+$", "", key)

# Helper for file names: replace umlauts so file names are plain ASCII.
ascii <- function(s) {
  s <- gsub("ö", "oe", s); s <- gsub("ü", "ue", s); s <- gsub("ä", "ae", s)
  gsub("[^A-Za-z0-9]", "_", s)
}


# -------------------------------------------------------------------------------------
# 1. GAUGES AND CATCHMENTS (from the GeoPackage)
# -------------------------------------------------------------------------------------
# st_read(file, layer) reads one layer of a GeoPackage into an sf data frame.
#   - gauges: 9 points (one per gauge)
#   - cum:    9 polygons, cumulative catchment = ALL land upstream of the gauge
#   - inc:    9 polygons, incremental catchment = cumulative minus the cumulative
#             catchments of the gauges directly upstream (they tile the whole area)
# st_zm() drops the 3rd (height) coordinate the cumulative polygons carry.
# st_make_valid() repairs tiny geometry errors (e.g. self-touching borders) that would
# otherwise make intersections fail.
gauges <- st_read(gpkg_file, "naab_gauge_points", quiet = TRUE) |>
  mutate(name = short_name(station_key))

st_layers(gpkg_file)

cum <- st_read(gpkg_file, "naab_cumulative_catchments", quiet = TRUE) |>
  st_zm() |> st_make_valid() |>
  mutate(name = short_name(station_key))
inc <- st_read(gpkg_file, "naab_incremental_subcatchments", quiet = TRUE) |>
  st_make_valid() |>
  mutate(name = short_name(primary_station))

# Named vector: catchment area (km2) per gauge, e.g. area["Lohma"]
area <- setNames(cum$harm_area_km2, cum$name)

cum %>% select(name, geom)
inc %>% select(name, geom)
x <-cum$geom[1]
# Gauge names sorted from smallest to largest catchment, and one fixed colour per gauge
ord <- names(sort(area))
pal <- setNames(hue_pal(l = 55, c = 90)(length(ord)), ord)

# The whole catchment we work in: Heitzenhofen (it contains all other 8)
ezg_hz <- cum |> filter(name == "Heitzenhofen")
ezg_hz

# -------------------------------------------------------------------------------------
# 2. THE RIVER SIZE THRESHOLD
# -------------------------------------------------------------------------------------
# Smallest gauge catchment = smallest river that is gauged. Every river with at least
# this upstream area counts as "relevant".
thr      <- min(area)                 # ~100.1 km2
thr_name <- names(which.min(area))    # "Lohma"
cat(sprintf("Threshold: upstream area >= %.1f km2 (catchment of gauge %s)\n", thr, thr_name))


# -------------------------------------------------------------------------------------
# 3. THE CERRA CELLS AS SQUARES
# -------------------------------------------------------------------------------------
# The NetCDF stores, per cell, its grid indices (grid_x, grid_y) and the centre in lon/lat.
# nc_open() opens the file, ncvar_get() reads one variable, ncatt_get(nc, 0, name) reads a
# global attribute (here: the definition of the CERRA projection), nc_close() closes it.
nc   <- nc_open(nc_file)
gx   <- ncvar_get(nc, "grid_x")
gy   <- ncvar_get(nc, "grid_y")
clon <- ncvar_get(nc, "center_lon")
clat <- ncvar_get(nc, "center_lat")
lcc  <- ncatt_get(nc, 0, "cerra_crs")$value     # projection string of CERRA ("+proj=lcc ...")
nc_close(nc)
n_cell <- length(gx)                             # 222 cells, numbered 1..222 in file order

# In the CERRA projection the centre of a cell is (in metres):
#   x = -2937000 + 5500 * grid_x ,  y = -2937000 + 5500 * grid_y
# (checked earlier against the overlap areas stored in the file: exact).
cx <- -2937000 + 5500 * gx
cy <- -2937000 + 5500 * gy

# Build one square polygon per cell: corners at centre +- 2750 m.
# st_polygon() wants a list with a matrix of corner coordinates, where the first corner is
# repeated at the end to close the ring. lapply() does this for every cell i and returns a
# list of polygons; st_sfc(..., crs = lcc) turns that list into a geometry column that knows
# its projection.
cell_sq <- st_sfc(lapply(seq_len(n_cell), function(i) {
  st_polygon(list(cbind(cx[i] + c(-1,  1, 1, -1, -1) * 2750,
                        cy[i] + c(-1, -1, 1,  1, -1) * 2750)))
}), crs = lcc)

# st_sf() makes an sf data frame: a normal column "cell" (1..222) plus the squares.
cells_sf <- st_sf(cell = seq_len(n_cell), geometry = cell_sq)
cells_sf
# A plain data frame we will fill with results, one row per cell.
cells <- data.frame(cell = seq_len(n_cell), grid_x = gx, grid_y = gy,
                    center_lon = clon, center_lat = clat)

# Helper: which cell does a point (x, y in CERRA metres) fall into?
# Invert the centre formula: grid index = round((x + 2937000) / 5500). Then look up which
# of our 222 cells has that (grid_x, grid_y) pair. match() returns the row number, or NA
# if the point lies outside our 222 cells.
cell_of_xy <- function(x, y) {
  ix <- round((x + 2937000) / 5500)
  iy <- round((y + 2937000) / 5500)
  match(paste(ix, iy), paste(gx, gy))
}

head(data.frame(gx, gy))
x0y0 <- -2937000
cell_of_xy(x0y0 + 586.5 *5500, x0y0 + 517 *5500)

# -------------------------------------------------------------------------------------
# 4. RIVERS: READ, KEEP THE RELEVANT ONES, INDICATOR PER CELL
# -------------------------------------------------------------------------------------
# The Europe file has ~940,000 segments. We only read those inside a rectangle around the
# catchment: st_bbox() gives the rectangle (xmin, ymin, xmax, ymax) of the polygon, we add
# a margin of 0.05 degrees, st_as_sfc() turns it into a polygon and st_as_text() into the
# text form ("WKT") that st_read(wkt_filter = ...) understands.
bb     <- st_bbox(ezg_hz) + c(-0.05, -0.05, 0.05, 0.05)
riv_bb <- st_read(hr_file, wkt_filter = st_as_text(st_as_sfc(bb)), quiet = TRUE) |>
  st_cast("LINESTRING", warn = FALSE)   # make sure every row is a simple line
riv_bb
print(object.size(riv_bb), units = "MB")
saveRDS(riv_bb, "Claude/riv_bb.rds")

ls <- riv_bb$geometry[[1]]
ls
st_coordinates(ls)
# st_transform() re-projects the geometries into the CERRA projection (metres).
net     <- st_transform(riv_bb, lcc)
seg_ids <- as.character(net$HYRIV_ID)

# Cell that contains the first vertex of each segment. NA means that point
# lies outside the 222 CERRA cells.
z <- rep(NA_integer_, nrow(net))
for (i in seq_len(nrow(net))) {
  first_ls <- net$geometry[[i]]
  z[i] <- cell_of_xy(first_ls[1, 1], first_ls[1, 2])
}
table(z)
sum(is.na(z))

# Heitzenhofen gauge in the same Lambert metres as the rivers and the cell centres.
oo <- gauges |> filter(name == "Heitzenhofen")
xy <- st_coordinates(st_transform(oo, lcc))
cell_of_xy(xy[, "X"], xy[, "Y"])

# All loaded segments, drawn in the CERRA Lambert projection (metres from its origin).
# datum = st_crs(net) makes the axes easting and northing in metres, rather than lon/lat.
p_net <- ggplot() +
  geom_sf(data = net, colour = "#1f5fa8", linewidth = 0.3, lineend = "round") +
  geom_point(data = data.frame(cx, cy), aes(cx, cy),
             size = 1.1, colour = "red3") +
  geom_point(data = data.frame(x = xy[, "X"], y = xy[, "Y"]), aes(x, y),
             shape = 23, size = 3.5, fill = "gold", colour = "black") +
  coord_sf(datum = st_crs(net)) +
  scale_x_continuous(labels = label_comma()) +
  scale_y_continuous(labels = label_comma()) +
  labs(title = "River segments in the CERRA Lambert projection",
       subtitle = "Red: centres of the 222 CERRA cells. Gold: Heitzenhofen gauge",
       x = "Easting (m)", y = "Northing (m)") +
  theme_bw(base_size = 11)
p_net
# (a) The relevant rivers for the MAP and the INDICATOR:
#     - upstream area >= threshold
#     - cut to the Heitzenhofen catchment: st_intersection(lines, polygon) keeps only the
#       part of every line that lies inside the polygon.
ezg_hz_lcc <- st_transform(ezg_hz, lcc)
riv_keep_lcc <- net |>
  filter(UPLAND_SKM >= thr) |>
  st_intersection(st_geometry(ezg_hz_lcc)) |>
  suppressWarnings()

bb_net <- st_bbox(net)
pad_m  <- 4000
riv_keep_lcc
net_panel <- function(rivers, title) {
  ggplot() +
    geom_sf(data = ezg_hz_lcc, fill = "grey93", colour = "grey30", linewidth = 0.3) +
    geom_sf(data = rivers, colour = "#1f5fa8", linewidth = 0.3, lineend = "round") +
    geom_point(data = data.frame(cx, cy), aes(cx, cy), size = 0.7, colour = "red3") +
    geom_point(data = data.frame(x = xy[, "X"], y = xy[, "Y"]), aes(x, y),
               shape = 23, size = 2.4, fill = "gold", colour = "black") +
    coord_sf(xlim = c(bb_net["xmin"] - pad_m, bb_net["xmax"] + pad_m),
             ylim = c(bb_net["ymin"] - pad_m, bb_net["ymax"] + pad_m),
             datum = st_crs(net), expand = FALSE) +
    scale_x_continuous(labels = label_comma()) +
    scale_y_continuous(labels = label_comma()) +
    labs(title = title, x = "Easting (m)", y = "Northing (m)") +
    theme_bw(base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 10),
          axis.text = element_text(size = 7),
          panel.grid = element_line(colour = "grey92"))
}

p_net <- net_panel(net, sprintf("All segments in the window (%d)", nrow(net)))
p_net2 <- net_panel(
  net |> filter(UPLAND_SKM >= thr),
  sprintf("Upstream area \u2265 %.0f km\u00b2 (%d)", thr, sum(net$UPLAND_SKM >= thr, na.rm = TRUE))
)
p_net3 <- net_panel(
  riv_keep_lcc,
  sprintf("Inside the Heitzenhofen catchment (%d)", nrow(riv_keep_lcc))
)

panel_row <- plot_grid(p_net, p_net2, p_net3, nrow = 1,
                       labels = "AUTO", align = "hv", axis = "tblr")
p_cmp <- ggdraw() +
  draw_plot(panel_row, x = 0, y = 0.055, width = 1, height = 0.88) +
  draw_label("River segments in the CERRA Lambert projection",
             x = 0.5, y = 0.975, fontface = "bold", size = 14) +
  draw_label("Grey: Heitzenhofen catchment.   Red: CERRA cell centres.   Gold: Heitzenhofen gauge.",
             x = 0.5, y = 0.025, size = 10) +
  theme(plot.background = element_rect(fill = "white", colour = NA))

p_cmp
ggsave("Plots_Descriptive/net_lambert_compare.png", p_cmp)




# riv_keep_lcc was built above: upstream area >= threshold, then cut to the
# Heitzenhofen catchment. sf warns that attributes are copied onto the pieces.

summary(net$UPLAND_SKM)
quantile(net$UPLAND_SKM, probs = 0.5)
# (b) Indicator: st_intersects(A, B) tests every square of A against every line of B and
#     returns, for every square, the list of line numbers that touch it. lengths() counts
#     them; "> 0" means at least one relevant river crosses the square.
#     (There is no explicit loop: sf hands this to the geometry library GEOS, which first
#     compares bounding boxes and only then does the exact line-polygon test.)
cells$river <- as.integer(lengths(st_intersects(cells_sf, riv_keep_lcc)) > 0)
cat(sprintf("Cells crossed by a relevant river: %d of %d\n", sum(cells$river), n_cell))

cells

# -------------------------------------------------------------------------------------
# 5. THE RIVER NETWORK AS POINTS WITH "DISTANCE TO THE END OF MY SEGMENT"
# -------------------------------------------------------------------------------------
# To measure distances ALONG the river we turn every segment into many points:
# st_segmentize(lines, 50) inserts extra points so that no two neighbouring points of a line
# are more than 50 m apart. The shape of the line does not change.
dens <- st_segmentize(net, dfMaxLength = step_m)
net
summary(net$CATCH_SKM)
# st_coordinates() returns a matrix with one row per point: X, Y and L1 = the row number of
# the line (segment) the point belongs to.
co  <- st_coordinates(dens)
co
pts <- data.frame(x = co[, "X"], y = co[, "Y"], row = co[, "L1"])
pts
nrow(co)
# For each segment separately (group_by(row)):
#   gap    = distance from this point to the NEXT point of the same segment (km);
#            the last point of a segment has no next point -> 0.
#   to_end = distance from this point to the downstream end of its segment, i.e. the sum
#            of all gaps from this point onwards. rev(cumsum(rev(gap))) is a "cumulative
#            sum from the back": for gaps (a, b, c, 0) it gives (a+b+c, b+c, c, 0).
#   Because lines run upstream -> downstream, the first point has to_end = segment length,
#   the last point has to_end = 0.
pts <- pts |>
  group_by(row) |>
  mutate(gap    = c(sqrt(diff(x)^2 + diff(y)^2), 0) / 1000,
         to_end = rev(cumsum(rev(gap)))) |>
  ungroup() |>
  mutate(seg    = seg_ids[row],              # segment id of every point
         upland = net$UPLAND_SKM[row],       # river size of every point's segment
         cell   = cell_of_xy(x, y))          # CERRA cell the point lies in (NA = outside)

# Segment length (km) and "next segment downstream", both looked up by segment id.
seg_len <- setNames(as.numeric(st_length(net)) / 1000, seg_ids)
nxt     <- setNames(as.character(net$NEXT_DOWN), seg_ids)


# -------------------------------------------------------------------------------------
# 6. PUT THE GAUGES ONTO THE RIVER NETWORK ("snapping")
# -------------------------------------------------------------------------------------
# A gauge point from the GeoPackage lies a few metres next to the HydroRIVERS line.
# For each gauge we look for the closest river point, but only on segments of a plausible
# size (upstream area between 0.5x and 2x the gauge catchment). Otherwise a gauge could be
# snapped onto a small side stream that happens to be closer.
# Result per gauge: the segment it sits on (g_seg) and its position on that segment, given
# as distance to the segment's downstream end (g_pos, km).

g_xy  <- st_coordinates(st_transform(gauges, lcc))
gname <- gauges$name
G     <- length(gname)
g_seg <- g_pos <- g_snap_m <- setNames(rep(NA, G), gname)
for (k in seq_len(G)) {
  a    <- area[gname[k]]
  cand <- which(pts$upland >= 0.5 * a & pts$upland <= 2 * a)          # plausible points
  d2   <- (pts$x[cand] - g_xy[k, 1])^2 + (pts$y[cand] - g_xy[k, 2])^2   # squared distances
  best <- cand[which.min(d2)]                                         # closest point
  g_seg[k]    <- pts$seg[best]
  g_pos[k]    <- pts$to_end[best]
  g_snap_m[k] <- sqrt(min(d2))
}
g_pos <- as.numeric(g_pos); names(g_pos) <- gname
cat("Gauges snapped onto HydroRIVERS (distance gauge point -> river line, m):\n")
print(round(g_snap_m))

g_seg
# -------------------------------------------------------------------------------------
# 7. RIVER DISTANCE FROM EVERY RIVER POINT TO EVERY GAUGE DOWNSTREAM OF IT
# -------------------------------------------------------------------------------------
# Step 7a: per SEGMENT. Start at the downstream end of segment s and walk downstream
# segment by segment (via NEXT_DOWN). Whenever we enter a segment that carries a gauge,
# the distance from the end of s to that gauge is
#     (length of all segments walked so far) + (segment length - gauge position g_pos)
# because the gauge sits g_pos km above the end of its segment.
# Result: matrix seg_off (rows = segments, columns = gauges), NA = gauge not downstream.
gauge_offsets <- function(s) {
  res <- setNames(rep(NA_real_, G), gname)
  walked <- 0
  cur <- nxt[s]
  while (!is.na(cur) && cur != "0" && cur %in% seg_ids) {   # stop when we leave our data
    for (k in which(g_seg == cur)) {                         # gauges on this segment
      if (is.na(res[k])) res[k] <- walked + seg_len[cur] - g_pos[k]
    }
    walked <- walked + seg_len[cur]
    cur <- nxt[cur]
  }
  res
}
# vapply() runs the function for every segment and collects the results; t() transposes so
# that rows are segments and columns are gauges.
seg_off <- t(vapply(seg_ids, gauge_offsets, numeric(G)))

# Step 7b: per POINT. A point with to_end km left on its segment is
#     to_end + seg_off[its segment, gauge]
# km away from each downstream gauge. If the gauge sits on the SAME segment and below the
# point (gauge position <= to_end), the distance is simply to_end - g_pos.
D <- pts$to_end + seg_off[pts$seg, , drop = FALSE]     # matrix: points x gauges (km)
for (k in seq_len(G)) {
  same <- pts$seg == g_seg[k] & pts$to_end >= g_pos[k]
  D[same, k] <- pts$to_end[same] - g_pos[k]
}

# The points we use from now on: on a relevant river (size >= threshold) AND draining to
# Heitzenhofen (distance to Heitzenhofen is known). This drops rivers of other basins and
# the piece of the outlet segment that lies below the Heitzenhofen gauge.
keep <- pts$upland >= thr & !is.na(D[, "Heitzenhofen"])
kp   <- pts[keep, ]
Dk   <- D[keep, , drop = FALSE]
cat(sprintf("River points used: %d (every %d m on %.0f km of relevant river)\n",
            nrow(kp), step_m, sum(kp$gap)))


# -------------------------------------------------------------------------------------
# 8. PER CELL: CLOSEST RIVER POINT, FIRST GAUGE DOWNSTREAM, DISTANCE
# -------------------------------------------------------------------------------------
# Helper: for one cell, choose the "anchor point" on the river.
#   - candidates: a logical vector saying which river points may be used
#   - if the cell is red and some candidate points lie INSIDE the cell, take the one inside
#     the cell that is closest to the cell centre (so the anchor really is "the river in
#     this cell");
#   - otherwise take the candidate closest to the cell centre anywhere (for black cells:
#     the nearest relevant river).
# Returns the row number in kp (or NA if there is no candidate at all).
anchor_point <- function(i, candidates, is_red) {
  idx <- which(candidates)
  if (!length(idx)) return(NA_integer_)
  if (is_red) {
    inside <- idx[kp$cell[idx] %in% i]
    if (length(inside)) idx <- inside
  }
  idx[which.min((kp$x[idx] - cx[i])^2 + (kp$y[idx] - cy[i])^2)]
}

all_pts <- rep(TRUE, nrow(kp))
cells$anchor <- vapply(seq_len(n_cell), function(i) anchor_point(i, all_pts, cells$river[i] == 1),
                       integer(1))

# Straight-line distance cell centre -> anchor point (0 to ~3.9 km for red cells).
cells$overland_km <- as.numeric(sqrt((kp$x[cells$anchor] - cx)^2 + (kp$y[cells$anchor] - cy)^2) / 1000)   # as.numeric: drop the array shape cx/cy carry from the NetCDF

# First gauge downstream = the gauge with the SMALLEST known distance from the anchor.
# apply(M, 1, f) applies f to every row of the matrix M.
A <- Dk[cells$anchor, , drop = FALSE]
cells$next_gauge         <- gname[apply(A, 1, which.min)]   # which.min ignores NA
cells$fd_next_gauge_km   <- apply(A, 1, min, na.rm = TRUE)
cells$fd_heitzenhofen_km <- A[, "Heitzenhofen"]

# Sanity check: the first gauge downstream should normally be the gauge whose INCREMENTAL
# catchment contains the anchor point. st_within(points, polygons) tells for each point
# which polygon it is in.
anchor_sf <- st_as_sf(data.frame(x = kp$x[cells$anchor], y = kp$y[cells$anchor]),
                      coords = c("x", "y"), crs = lcc)
w <- st_within(anchor_sf, st_transform(inc, lcc))
cells$zone_of_anchor <- vapply(w, function(j) if (length(j)) inc$name[j[1]] else NA_character_,
                               character(1))
cat(sprintf("Next gauge = incremental zone of the anchor point for %d of %d cells\n",
            sum(cells$next_gauge == cells$zone_of_anchor, na.rm = TRUE), n_cell))

write.csv(cells |> select(-anchor), "Claude/naab_cells_next_gauge.csv", row.names = FALSE)


# -------------------------------------------------------------------------------------
# 9. FIGURE 1: CELLS ON A RELEVANT RIVER (red) VS NOT (black)  (= earlier figure 6)
# -------------------------------------------------------------------------------------
# For maps we go back to lon/lat (EPSG:4326).
riv_keep_ll <- st_transform(riv_keep_lcc, 4326)
cell_sq_ll  <- st_transform(cell_sq, 4326)
cum_plot    <- cum |> mutate(name = factor(name, levels = rev(ord))) |> arrange(name)  # big first

# Labels for the gauges: "Name (River)" and the catchment area.
gauge_lab <- gauges |>
  mutate(lab = sprintf("%s (%s)\n%s km²", name, river, comma(round(area[name]))),
         lon = st_coordinates(gauges)[, 1],
         lat = st_coordinates(gauges)[, 2])

theme_map <- theme_bw(base_size = 11) +
  theme(panel.grid = element_line(colour = "grey92"), legend.position = "bottom")

p1 <- ggplot() +
  geom_sf(data = cum_plot, aes(fill = name, colour = name), alpha = 0.15, linewidth = 0.6) +
  geom_sf(data = cell_sq_ll, fill = NA, colour = "grey55", linewidth = 0.12) +
  geom_sf(data = riv_keep_ll, aes(linewidth = UPLAND_SKM), colour = "#1f5fa8", lineend = "round") +
  geom_point(data = cells |> filter(river == 0), aes(center_lon, center_lat),
             size = 0.7, colour = "grey15") +
  geom_point(data = cells |> filter(river == 1), aes(center_lon, center_lat),
             size = 2.0, colour = "red3") +
  geom_sf(data = gauges, shape = 21, size = 2.8, fill = "black", colour = "white", stroke = 0.8) +
  geom_label_repel(data = gauge_lab, aes(lon, lat, label = lab, colour = name),
                   size = 2.8, lineheight = 0.9, label.size = 0.25, fill = alpha("white", 0.85),
                   min.segment.length = 0, box.padding = 0.5, seed = 1) +
  scale_fill_manual(values = pal, guide = "none") +
  scale_colour_manual(values = pal, guide = "none") +
  scale_linewidth_continuous(trans = "log10", range = c(0.4, 2.2), limits = c(100, 6000),
                             breaks = c(100, 1000, 5000), labels = comma,
                             name = "Upstream area (km²)") +
  labs(title = "Naab to Heitzenhofen: rivers at least as large as the smallest gauged river",
       subtitle = sprintf(paste0("Kept: %d HydroRIVERS segments with upstream area ≥ %.0f km² (= %s gauge catchment),\n",
                                 "%.0f km of river. Red: %d of %d cells (%.0f%%) whose 5.5 km square (grey) is crossed by a kept river."),
                          nrow(riv_keep_lcc), thr, thr_name,
                          sum(as.numeric(st_length(riv_keep_lcc))) / 1000,
                          sum(cells$river), n_cell, 100 * mean(cells$river)),
       x = "Longitude", y = "Latitude") +
  coord_sf(crs = 4326) + theme_map
ggsave(file.path(out_dir, "01_cells_mainrivers.png"), p1, width = 8, height = 9, dpi = 200)
ggsave(file.path(out_dir, "01_cells_mainrivers.pdf"), p1, width = 8, height = 9)


# -------------------------------------------------------------------------------------
# 10. THE GAUGE FLOW GRAPH
# -------------------------------------------------------------------------------------
# River distance from every gauge to every gauge downstream of it: treat the gauge like a
# river point that sits g_pos km above the end of its segment (same logic as section 7).
DG <- matrix(NA_real_, G, G, dimnames = list(from = gname, to = gname))
for (k in seq_len(G)) {
  DG[k, ] <- g_pos[k] + seg_off[g_seg[k], ]
  for (j in seq_len(G)) {
    if (j != k && g_seg[j] == g_seg[k] && g_pos[j] <= g_pos[k]) DG[k, j] <- g_pos[k] - g_pos[j]
  }
  DG[k, k] <- NA
}

# Direct downstream neighbour = the closest gauge downstream (first gauge the water reaches).
edges <- do.call(rbind, lapply(gname, function(a) {
  if (all(is.na(DG[a, ]))) return(NULL)                    # Heitzenhofen: nothing below
  b <- gname[which.min(DG[a, ])]
  data.frame(from = a, to = b, river_km = DG[a, b])
}))
write.csv(edges, "Claude/naab_gauge_edges.csv", row.names = FALSE)
cat("Gauge flow graph (river distance in km):\n"); print(edges, row.names = FALSE)

# Cross-check with the polygons: gauge A is upstream of B if A's point lies inside B's
# cumulative catchment. The direct downstream gauge of A is then the SMALLEST such B.
inside <- st_within(gauges, cum, sparse = FALSE)          # TRUE/FALSE matrix gauges x catchments
dimnames(inside) <- list(gname, cum$name)
poly_down <- sapply(gname, function(a) {
  b <- setdiff(cum$name[inside[a, ]], a)
  if (length(b)) b[which.min(area[b])] else NA
})
cat("Network graph agrees with polygon nesting:",
    all(poly_down[edges$from] == edges$to), "\n")

# --- layout of the graph (drawn by hand, no extra package needed) ---
# Heitzenhofen at the bottom (depth 0), its direct upstream gauges one level higher, etc.
# Horizontal position: leaves (gauges with nothing upstream) get positions 1, 2, 3, ...
# from west to east; every other gauge sits horizontally in the middle of its upstream gauges.
# With a normal y axis, depth 0 (Heitzenhofen) is at the bottom and the headwaters are on
# top, like south/north on the map.
down  <- setNames(edges$to, edges$from)                  # e.g. down["Erbendorf"] = "Windischeschenbach"
g_lon <- setNames(st_coordinates(gauges)[, 1], gname)
upstream_of <- function(n) names(down)[down == n]
xpos <- c(); depth <- c(); leaf_counter <- 0
place <- function(n, d) {                                # recursive: place n, then its upstream gauges
  depth[n] <<- d                                         # <<- writes to the variable outside the function
  ups <- upstream_of(n)
  ups <- ups[order(g_lon[ups])]                          # west to east
  if (!length(ups)) {
    leaf_counter <<- leaf_counter + 1
    xpos[n] <<- leaf_counter
  } else {
    for (u in ups) place(u, d + 1)
    xpos[n] <<- mean(xpos[ups])
  }
}
place("Heitzenhofen", 0)

nodes <- data.frame(name = gname, x = xpos[gname], y = depth[gname],
                    river = gauges$river) |>
  mutate(lab = sprintf("%s\n(%s)\ncum. %s km² | incr. %s km²", name, river,
                       comma(round(area[name])),
                       comma(round(inc$incremental_km2[match(name, inc$name)]))))
ed <- edges |>
  mutate(x0 = xpos[from], y0 = depth[from], x1 = xpos[to], y1 = depth[to],
         # shorten the arrows a bit at both ends so they do not run into the label boxes
         xs = x0 + 0.22 * (x1 - x0), ys = y0 + 0.22 * (y1 - y0),
         xe = x0 + 0.78 * (x1 - x0), ye = y0 + 0.78 * (y1 - y0),
         xm = (x0 + x1) / 2, ym = (y0 + y1) / 2)

p2 <- ggplot() +
  geom_segment(data = ed, aes(x = xs, y = ys, xend = xe, yend = ye),
               arrow = arrow(length = unit(3, "mm"), type = "closed"),
               colour = "#1f5fa8", linewidth = 0.8) +
  geom_label(data = ed, aes(xm, ym, label = sprintf("%.1f km", river_km)),
             size = 3.2, colour = "#1f5fa8", fill = "white", linewidth = 0) +
  geom_label(data = nodes, aes(x, y, label = lab, fill = name), size = 3, lineheight = 0.9,
             alpha = 0.35, linewidth = 0.3) +
  scale_fill_manual(values = pal, guide = "none") +
  scale_y_continuous(expand = expansion(add = 0.45)) +   # extra room above/below the boxes
  scale_x_continuous(expand = expansion(add = 0.7)) +
  labs(title = "Naab: flow graph of the gauges",
       subtitle = paste0("Arrow A -> B: water passing gauge A reaches gauge B next. ",
                         "Number on the arrow: distance along the river (HydroRIVERS).\n",
                         "cum. = cumulative catchment (all land upstream), incr. = incremental catchment ",
                         "(cum. minus the gauges directly upstream)."),
       x = NULL, y = NULL) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), plot.margin = margin(10, 10, 10, 10),
        plot.background = element_rect(fill = "white", colour = NA))
ggsave(file.path(out_dir, "02_gauge_flow_graph.png"), p2, width = 11, height = 7.5, dpi = 200)
ggsave(file.path(out_dir, "02_gauge_flow_graph.pdf"), p2, width = 11, height = 7.5)



s <- g_seg["Lohma"]
s
gauge_offsets(s)
g_seg
# -------------------------------------------------------------------------------------
# 11. PER GAUGE: CELLS OF ITS CATCHMENT, RED/BLACK, RIVER DISTANCE TO THAT GAUGE
# -------------------------------------------------------------------------------------
# For gauge g:
#   cells of g      = cells whose square overlaps g's cumulative catchment (overlap area > 0)
#   red for g       = a relevant river INSIDE g's catchment crosses the square
#   distance to g   = river distance from the cell's anchor point to gauge g, where the anchor
#                     may only be a river point that drains THROUGH g (Dk[, g] known)
inc_lcc <- st_transform(inc, lcc)
cum_lcc <- st_transform(cum, lcc)
per_gauge <- list()
plots     <- list()

for (g in ord) {                                   # from the smallest to the largest catchment
  poly_g <- st_geometry(cum_lcc[cum_lcc$name == g, ])

  # overlap of every square with the catchment: st_intersection keeps only the overlapping
  # pieces (with their "cell" number); st_area measures them (m2).
  ov <- suppressWarnings(st_intersection(cells_sf, poly_g))
  ov$overlap_m2 <- as.numeric(st_area(ov))
  ov <- ov[ov$overlap_m2 > 0, ]
  ids <- ov$cell                                   # the cells of this gauge's catchment

  # relevant rivers inside g's catchment, and which of g's cells they cross
  riv_g <- suppressWarnings(st_intersection(riv_keep_lcc, poly_g))
  red_g <- if (nrow(riv_g)) lengths(st_intersects(cells_sf[ids, ], riv_g)) > 0 else rep(FALSE, length(ids))

  # anchor point and distance, only using river points upstream of g
  upstream_pts <- !is.na(Dk[, g])
  anc <- vapply(seq_along(ids), function(m) anchor_point(ids[m], upstream_pts, red_g[m]), integer(1))
  ok  <- !is.na(anc)                               # cells for which an anchor was found
  fd  <- rep(NA_real_, length(ids))                # river distance to g (km)
  ovl <- rep(NA_real_, length(ids))                # straight line centre -> anchor (km)
  fd[ok]  <- Dk[anc[ok], g]
  ovl[ok] <- sqrt((kp$x[anc[ok]] - cx[ids[ok]])^2 + (kp$y[anc[ok]] - cy[ids[ok]])^2) / 1000

  tab <- data.frame(gauge = g, cell = ids, center_lon = clon[ids], center_lat = clat[ids],
                    overlap_fraction = ov$overlap_m2 / 5500^2, river = as.integer(red_g),
                    fd_to_gauge_km = fd, overland_km = ovl)
  per_gauge[[g]] <- tab

  # ---- the map for gauge g ----
  ups_g  <- setdiff(gname[inside[, g]], g)               # gauges upstream of g
  inc_in <- inc |> filter(name %in% c(g, ups_g))          # incremental zones inside g's catchment
  sq_ll  <- st_transform(cell_sq[ids], 4326)
  lim    <- st_bbox(sq_ll)                                # zoom to g's cells
  tsize  <- if (length(ids) > 120) 1.9 else if (length(ids) > 40) 2.4 else 3.2   # text size
  psize  <- if (length(ids) > 120) 1.6 else 2.4
  tab$lab <- ifelse(is.na(tab$fd_to_gauge_km), "–", sprintf("%.0f", tab$fd_to_gauge_km))
  # place the distance label a little above the point: 1/4 of a cell height in degrees
  dy <- 0.25 * 5500 / 111320

  p <- ggplot() +
    geom_sf(data = cum |> filter(name == g), fill = pal[g], alpha = 0.10, colour = pal[g], linewidth = 0.8) +
    geom_sf(data = inc_in, fill = NA, colour = "grey45", linewidth = 0.3, linetype = "22") +
    geom_sf(data = sq_ll, fill = NA, colour = "grey70", linewidth = 0.15) +
    { if (nrow(riv_g)) geom_sf(data = st_transform(riv_g, 4326), colour = "#1f5fa8", linewidth = 0.7) } +
    geom_point(data = tab |> filter(river == 0), aes(center_lon, center_lat), size = psize * 0.6, colour = "grey15") +
    geom_point(data = tab |> filter(river == 1), aes(center_lon, center_lat), size = psize, colour = "red3") +
    geom_text(data = tab, aes(center_lon, center_lat + dy, label = lab,
                              colour = ifelse(river == 1, "red", "black")),
              size = tsize, show.legend = FALSE) +
    scale_colour_manual(values = c(red = "red3", black = "grey20"), guide = "none") +
    geom_sf(data = gauges |> filter(name %in% ups_g), shape = 21, size = 2.4, fill = "white", colour = "grey20") +
    geom_sf(data = gauges |> filter(name == g), shape = 23, size = 4, fill = "gold", colour = "black") +
    geom_label_repel(data = gauge_lab |> filter(name %in% c(g, ups_g)),
                     aes(lon, lat, label = name), size = 2.6, label.size = 0.2,
                     fill = alpha("white", 0.85), min.segment.length = 0, seed = 1) +
    coord_sf(crs = 4326, xlim = lim[c("xmin", "xmax")], ylim = lim[c("ymin", "ymax")]) +
    labs(title = sprintf("Gauge %s (%s): %s km² catchment, %d cells, %d red",
                         g, gauges$river[gname == g], comma(round(area[g])), length(ids), sum(red_g)),
         subtitle = paste0("Red = a river with upstream area ≥ ", round(thr), " km² inside this catchment crosses the 5.5 km cell.\n",
                           "Number = river distance (km) to the gauge (gold diamond): red cells from the river in the cell,\n",
                           "black cells from the nearest such river (straight-line part not added). Dashed: incremental zones."),
         x = "Longitude", y = "Latitude") +
    theme_bw(base_size = 10) + theme(panel.grid = element_line(colour = "grey92"))

  plots[[g]] <- p
  nr <- sprintf("%02d", match(g, ord))
  ggsave(file.path(gauge_dir, paste0(nr, "_", ascii(g), ".png")), p, width = 8, height = 8.5, dpi = 200)
}

per_gauge_df <- do.call(rbind, per_gauge)
write.csv(per_gauge_df, "Claude/naab_cells_per_gauge.csv", row.names = FALSE)

# All 9 maps in one multi-page PDF: open a PDF "device", print each plot (one page each),
# close the device with dev.off().
pdf(file.path(out_dir, "03_per_gauge_all.pdf"), width = 8, height = 8.5)
for (g in ord) print(plots[[g]])
invisible(dev.off())

cat("Cells per gauge catchment (red / total):\n")
print(per_gauge_df |> group_by(gauge) |>
        summarise(cells = n(), red = sum(river), max_fd_km = round(max(fd_to_gauge_km, na.rm = TRUE), 1),
                  missing_fd = sum(is.na(fd_to_gauge_km))) |>
        arrange(cells), n = Inf)
cat("Heitzenhofen cells found by overlap:", nrow(per_gauge[["Heitzenhofen"]]), "(NetCDF has", n_cell, ")\n")


# -------------------------------------------------------------------------------------
# 12. SAVE THE DATA FRAMES AS R OBJECTS (.rds) FOR USE IN OTHER SCRIPTS
# -------------------------------------------------------------------------------------
# saveRDS(object, file) writes ONE R object to a file, exactly as it is in memory
# (column types, factors, NA, etc. are preserved; a CSV would turn everything into text).
# In another script you get it back with
#     cells <- readRDS("naab_cells_next_gauge.rds")      # file lies in the project root
# and you choose the name on the left yourself.
cells_out <- cells |> select(-anchor)        # "anchor" is only an internal row number
rownames(per_gauge_df) <- NULL               # rbind() had created row names like "Lohma.1"

saveRDS(cells_out,    "naab_cells_next_gauge.rds")          # project root (outermost folder)
saveRDS(per_gauge_df, "Claude/naab_cells_per_gauge.rds")
saveRDS(edges,        "Claude/naab_gauge_edges.rds")
cat("Saved: naab_cells_next_gauge.rds (project root), Claude/naab_cells_per_gauge.rds, naab_gauge_edges.rds\n")
