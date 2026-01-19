library(lidR)
library(dplyr)
library(sf)
library(terra)
library(tools)
library(progress)

# Paths
# input_dir <- "E:/Riparian/Artlish_ALS/Art_Norm"
input_dir <- "path/to/catalouge"
# input_dir <- "E:/Paper4/Riparian_scenarios/regrow_las/Artlish_tiles/rest"
output_dir <- "path/to/new/catalouge"
# template_tree <- readLAS("path/to/template_tree.laz")
template_tree <- readLAS("/template_tree")
# Force CRS for template
projection(template_tree) <- 3005 #or similar crs if needed


## buffers

lines <- st_read("/streams.shp")

RZ <- lines %>%
  filter(!Class == "S4") %>%
  mutate(
    buffer_distance = case_when(
      Class == "S1" ~ 50,
      Class == "S2" ~ 30,
      Class == "S3" ~ 20,
      TRUE ~ 50  # Default to 0 if Class does not match
    ),
    geometry = st_buffer(geometry, dist = buffer_distance)  # Buffer by the specific distance
  ) %>%
  group_by(Class) %>%
  summarise(geometry = st_union(geometry))

plot(RZ)
# Get list of LAS/LAZ files
tile_files <- list.files(input_dir, pattern = "\\.la[sz]$", full.names = TRUE)

# # Get base names of already processed tiles (without _modified)
processed_tiles <- gsub("_modified$", "", tools::file_path_sans_ext(basename(
  list.files(output_dir, pattern = "\\.la[sz]$")
)))

# Get all input LAS/LAZ tiles
tile_files <- list.files(input_dir, pattern = "\\.la[sz]$", full.names = TRUE)

# Extract base tile names (without extension)
tile_names <- tools::file_path_sans_ext(basename(tile_files))

# Filter to only unprocessed files
las_files <- tile_files[!tile_names %in% processed_tiles]
# Progress bar
pb <- progress_bar$new(
  format = "[:bar] :current/:total (:percent) | Tile: :tile",
  total = length(tile_files),
  clear = FALSE,
  width = 60
)

### version to use if there are some sections without tree replacements and the iteration needs to re-write the same unmodified files
for (tile_path in las_files) {
  tile_name <- tools::file_path_sans_ext(basename(tile_path))
  pb$tick(tokens = list(tile_name = tile_name))
  
  las_original <- readLAS(tile_path)  # store unmodified copy
  if (is.null(las_original)) {
    message("Could not read tile: ", tile_name)
    next
  }
  
  las <- filter_poi(las_original, Z > 0)  # work on filtered copy
  projection(las) <- 3005  # Set CRS

  # Remove points below ground
  las <- filter_poi(las, Z > 0)
  projection(las) <- 3005  # Set CRS

  # Segment trees
  chm <- rasterize_canopy(las, res = 1, algorithm = p2r(0.15))
  kernel <- matrix(1, 3, 3)
  schm <- terra::focal(chm, w = kernel, fun = median, na.rm = TRUE)
  ttops <- locate_trees(schm, lmf(ws = 5))
  las <- segment_trees(las, algorithm = dalponte2016(chm = schm, treetops = ttops))

  # Compute convex hulls
  cvx_hulls <- crown_metrics(las, func = .stdtreemetrics, geom = "convex")

  # Filter to valid polygons only
  cvx_hulls <- cvx_hulls %>%
    filter(
      !st_is_empty(geometry),
      st_is_valid(geometry),
      st_geometry_type(geometry) %in% c("POLYGON", "MULTIPOLYGON")
    )

  # Filter crowns within RZ
  cvx_hulls <- tryCatch({
    st_transform(cvx_hulls, 3005) %>%
      st_filter(RZ, .predicate = st_intersects)
  }, error = function(e) {
    message("Geometry error on tile ", tile_name, ": ", e$message)
    writeLines(tile_name, "tiles_with_geometry_errors.txt", append = TRUE)
    return(NULL)
  })

  if (is.null(cvx_hulls) || nrow(cvx_hulls) == 0) {
    message("No crowns within RZ for tile ", tile_name, " — writing original LAS.")
    output_path <- file.path(output_dir, basename(tile_path))
    writeLAS(las, output_path)
    next
  }

  # Filter crowns to replace
  crowns_to_replace <- cvx_hulls %>% filter(Z < 40)

  # Randomly drop 70% under 25m
  set.seed(123)
  under25 <- which(crowns_to_replace$Z < 25)
  if (length(under25) > 0) {
    remove_idx <- sample(under25, floor(0.3 * length(under25)))
    crowns_to_replace <- crowns_to_replace[-remove_idx, ]
  }

  if (nrow(crowns_to_replace) == 0) {
    message("No crowns to replace for tile ", tile_name, " — writing original LAS.")
    output_path <- file.path(output_dir, basename(tile_path))
    writeLAS(las, output_path)
    next
  }

  # Clip crowns to remove
  to_remove_las_list <- lapply(1:nrow(crowns_to_replace), function(i) {
    clip_roi(las, crowns_to_replace$geometry[i])
  })
  to_remove_las <- do.call(rbind, to_remove_las_list)

  # Remove those points
  las_cleaned <- filter_poi(las, !(paste(X, Y, Z) %in% paste(to_remove_las$X, to_remove_las$Y, to_remove_las$Z)))

  # Generate replacements
  replacements <- lapply(1:nrow(crowns_to_replace), function(i) {
    centroid <- st_coordinates(st_centroid(crowns_to_replace$geometry[i]))
    dx <- centroid[1] - mean(template_tree@data$X)
    dy <- centroid[2] - mean(template_tree@data$Y)

    new_data <- as.data.frame(template_tree@data)  # Force data.frame

    if (!is.data.frame(new_data)) {
      stop("template_tree@data is not a data frame.")
    }

    # Fill missing cols
    missing_cols <- setdiff(names(las_cleaned@data), names(new_data))
    for (col in missing_cols) {
      new_data[[col]] <- NA
    }

    # Match column order
    new_data <- new_data[, names(las_cleaned@data), drop = FALSE]

    # Shift coords
    new_data$X <- new_data$X + dx
    new_data$Y <- new_data$Y + dy

    tree_shifted <- LAS(new_data, header = template_tree@header)
    projection(tree_shifted) <- projection(las_cleaned)
    return(tree_shifted)
  })
  tree_combined <- do.call(rbind, replacements)
  projection(tree_combined) <- projection(las_cleaned)

  # Combine and write
  las_final <- rbind(las_cleaned, tree_combined)
  output_path <- file.path(output_dir, basename(tile_path))
  writeLAS(las_final, output_path)
  message("Saved modified tile: ", output_path)
}