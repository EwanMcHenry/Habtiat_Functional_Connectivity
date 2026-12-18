---
title: "Mapping LaNaR"
author: "Ewan McHenry"
server: shiny
parameters:
  this.ts: "Cumbria"
  render: false
---

```{r libraries}
# load libraries and functions - read subscript 01 ----
source("subparts of calculation\\sub00- loading libraries and functions.R")

```

```{r config}
#| output: false
#| message: false
#| 
source("subparts of calculation\\sub01 - configuration.R") # configureation file

this.ts <- "Cumbria"

connectivity_metrics <- c(
  "Functional connectivity (LCD)" = "hex.standardised.lcd.eca",
  "Functional connectivity (Euclidean)" = "hex.standardised.euclid.eca"
)

```

```{r load-data}
load(paste0(
  func.conect.path,
  "\\analysis outputs\\",
  "all_treescapes_all_years_lcmres", constants$lcm.res,
  "\\", paste(years.considered, collapse = "-"), "_scapes_",
  paste(substr(pulling_landscapes, 1, 2), collapse = "-"),
  ".RData"
))
```

```{r curate-data}




# pull out this.ts data and build a single sf with all interesting data from each year of interest
this.ts_all_years.hexgrid_long <- map2_dfr(
  all_ts.hexgrid[[this.ts]],
  years.considered,
  ~ .x %>%
    mutate(year = .y)
)
  

#delete this once rerun complteed
#standardise by terrestrial area of hex - i.e. this is eca if hex was complete  - max number of cells in any hex/ number of non-coastal land cells in this hex
this.ts_all_years.hexgrid_long$hex.standardised.lcd.eca = this.ts_all_years.hexgrid_long$hex.lcd.eca *(max(this.ts_all_years.hexgrid_long$noncoastal_water_area)/this.ts_all_years.hexgrid_long$noncoastal_water_area)
this.ts_all_years.hexgrid_long$hex.standardised.lcd.eca[is.na(this.ts_all_years.hexgrid_long$hex.standardised.lcd.eca)] = 0

this.ts_all_years.hexgrid_long$hex.standardised.euclid.eca = this.ts_all_years.hexgrid_long$hex.euclid.eca *(max(this.ts_all_years.hexgrid_long$noncoastal_water_area)/this.ts_all_years.hexgrid_long$noncoastal_water_area)
this.ts_all_years.hexgrid_long$hex.standardised.euclid.eca[is.na(this.ts_all_years.hexgrid_long$hex.standardised.euclid.eca)] = 0



# function - model by grid cell  


calculate_connectivity_trends <- function(
    data,
    metric = "hex.standardised.lcd.eca"
) {
  
  data %>%
    st_drop_geometry() %>%
    select(
      grid_id,
      year,
      value = all_of(metric)
    ) %>%
    group_by(grid_id) %>%
    nest() %>%
    mutate(
      
      model = map(
        data,
        ~ lm(value ~ year, data = .x)
      ),
      
      slope = map_dbl(
        model,
        ~ coef(.x)[["year"]]
      ),
      
      r_squared = map_dbl(
        model,
        ~ summary(.x)$r.squared
      ),
      
      p_value = map_dbl(
        model,
        ~ coef(summary(.x))[["year", "Pr(>|t|)"]]
      ),
      
      first_value = map_dbl(
        data,
        ~ .x$value[which.min(.x$year)]
      ),
      
      last_value = map_dbl(
        data,
        ~ .x$value[which.max(.x$year)]
      ),
      
      absolute_change = last_value - first_value,
      
      percentage_change = if_else(
        first_value == 0,
        NA_real_,
        100 * (last_value - first_value) / first_value
      )
    ) %>%
    select(
      grid_id,
      slope,
      r_squared,
      p_value,
      first_value,
      last_value,
      absolute_change,
      percentage_change
    )
}

  
landscape_trends <- calculate_connectivity_trends(
  this.ts_all_years.hexgrid_long,
  metric = "hex.standardised.lcd.eca"
)

this.ts_trend_map <- 
  #create consistent geometry
    this.ts_all_years.hexgrid_long %>%
  select(grid_id, hex.grid0) %>%
  distinct(grid_id, .keep_all = TRUE) %>%
  # join trends data
  left_join(
    landscape_trends,
    by = "grid_id"
  )%>%
  st_as_sf()

```
```{r leaflet-setup}

# extract info for interactive part ----
this.ts_timeseries <- this.ts_all_years.hexgrid_long %>%
  st_drop_geometry() %>%
  select(
    grid_id,
    year,
    lcd_eca = hex.standardised.lcd.eca,
    euclid_eca = hex.standardised.euclid.eca
  )%>%
  left_join(
    landscape_trends %>%
       select(
        grid_id,
        slope,
        r_squared,
        p_value,
        first_value,
        last_value
      ),
    by = "grid_id"
  )



# colour config for map ----
trend_limit <- quantile(
  abs(this.ts_trend_map$slope),
  0.98,
  na.rm = TRUE
)

trend_pal <- colorNumeric(
  palette = c("#E6200B", "#CFCFCC", "#E6C70C"),
  domain = c(-trend_limit, trend_limit),
  na.color = "transparent"
)
fillColor = ~trend_pal(
  pmax(
    pmin(slope, trend_limit),
    -trend_limit
  )
)

# leaflet map ----

this.ts_trend_map_leaflet <- this.ts_trend_map %>%
  st_transform(4326) %>%
  mutate(
    slope_plot = pmax(
      pmin(slope, trend_limit),
      -trend_limit
    )
  )


leaflet0 <- this.ts_trend_map_leaflet %>%
  leaflet() %>%
  addProviderTiles(
    providers$OpenStreetMap
  ) %>%
  addPolygons(
    fillColor = ~trend_pal(slope_plot),
    fillOpacity = 0.7,
    weight = 0.5,
    color = "grey",
    layerId = ~grid_id
  ) %>%
  addLegend(
    pal = trend_pal,
    values = c(-trend_limit, 0, trend_limit),
    title = "Annual change"
  )%>%
  addControl(
    html = "<b>Click a hexagon for more information</b>",
    position = "topright"
  )


```
```{r shiny_setup}

ui <- fluidPage(
  
  titlePanel("Functional connectivity"),
  
  leafletOutput(
    "map",
    height = "700px"
  ),
  
plotOutput(
    "timeseries",
    height = "500px",
    click = "timeseries_click"
))

server <- function(input, output, session) {
  
  # grid cell selectiable through clicking on the map or graph

  selected_grid_id <- reactiveVal(NULL)
  observeEvent(input$map_shape_click, {
    selected_grid_id(
      input$map_shape_click$id
      )
    })
  
    # render initial map
  output$map <- renderLeaflet({
    leaflet0
  })
  
  # map click observer to highlight selected cell
  observe({
    req(selected_grid_id())
    
    leafletProxy("map") %>%
      clearGroup("selected") %>%
      addPolygons(
      data = this.ts_trend_map_leaflet %>%
        filter(grid_id == selected_grid_id()),
      
      fill = FALSE,
      color = "black",
      weight = 2,
      opacity = 1,
      group = "selected"
    )
    })
  
  # render time series plot for selected cell
  output$timeseries <- renderPlot({
    
    req(selected_grid_id())
    
    selected_data <- this.ts_timeseries %>%
        filter(grid_id == selected_grid_id())
    
    background_data <- this.ts_timeseries %>%
        filter(grid_id != selected_grid_id())
    
    selected_stats <- landscape_trends %>%
      filter(grid_id == selected_grid_id()) %>%
      mutate(
        label = paste0(
          "Grid ID: ", grid_id, "\n",
          "Mean annual change: ",
          round(slope, 2),
          " ha/year\n",
          "R² = ",
          round(r_squared, 2)
        )
      )
    
    
    ggplot() +
        
        # all other cells in background
        geom_line(
            data = background_data,
            aes(
                x = year,
                y = lcd_eca,
                group = grid_id,
                colour = slope
            ),
            alpha = 0.3,
            linewidth = 0.4
        ) +
        
      
      
        # selected cell
        geom_line(
            data = selected_data,
            aes(
                x = year,
                y = lcd_eca,
                colour = slope
            ),
            linewidth = 2
        ) +
        
        geom_point(
            data = selected_data,
            aes(
                x = year,
                y = lcd_eca,
                fill = slope
            ),
            colour = "black",
            size = 3,
            shape = 21
        ) +
          
              # selected grid trend
        geom_smooth(
          data = selected_data,
          aes(
            x = year,
            y = lcd_eca
          ),
          method = "lm",
          se = FALSE,
          colour = "black",
          linetype = "dashed",
          linewidth = 0.8
        ) +
    
      scale_colour_gradient2(
        low = "#E6200B",
        mid = "#CFCFCC",
        high = "#E6C70C",
        midpoint = 0,
        limits = c(-trend_limit, trend_limit),
        oob = scales::squish,
        name = "ECA\nMean annual change (ha)"
        ) +
      
      scale_fill_gradient2(guide = "none",
                           low = "#E6200B",
                           mid = "#CFCFCC",
                           high = "#E6C70C",
                           midpoint = 0,
                           limits = c(-trend_limit, trend_limit),
                           oob = scales::squish
                    ) +

        theme_pubr() +
        
        labs(
            x = "Year",
            y = "ECA (least-cost)",
            title = NULL
        ) +
      
      annotate(
        "text",
        x = max(selected_data$year),
        y = max(selected_data$lcd_eca),
        label = selected_stats$label,
        hjust = 1,
        vjust = 0,
        size = 5,
        # make bold
        fontface = "bold"
      )
})
}

shinyApp(ui, server)

```