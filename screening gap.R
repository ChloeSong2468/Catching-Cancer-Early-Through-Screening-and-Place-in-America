library(shiny)
library(bslib)
library(tidyverse)
library(plotly)

base_dir <- file.path("data", "processed")
county <- read_csv(file.path(base_dir, "county_joined.csv"), col_types = cols(fips = col_character()), show_col_types = FALSE)
breast <- read_csv(file.path(base_dir, "cancer_by_county_site.csv"), col_types = cols(fips = col_character()), show_col_types = FALSE) |>
  filter(site == "Female Breast", event_type == "Mortality") |>
  select(fips, breast_mortality = rate) |>
  inner_join(county |> select(fips, county, state, pl_MAMMOUSE, median_income, uninsured), by = "fips") |>
  drop_na(breast_mortality, pl_MAMMOUSE, median_income, uninsured)
model <- lm(breast_mortality ~ pl_MAMMOUSE + median_income + uninsured, data = breast)
screen_range <- range(breast$pl_MAMMOUSE, na.rm = TRUE)

ui <- page_sidebar(
  title = "Screening Gap: model scenario",
  sidebar = sidebar(
    sliderInput("screen", "Hypothetical county mammography prevalence (%)",
                min = floor(screen_range[1]), max = ceiling(screen_range[2]),
                value = round(median(breast$pl_MAMMOUSE)), step = 1),
    helpText("Income and uninsured prevalence are held at their sample medians."),
    helpText("This is a descriptive model scenario, not a causal estimate."),
    helpText("The shaded band is a 95% confidence interval for the mean model estimate. The value above shows a wider 95% prediction interval for an individual county.")
  ),
  h3("Estimated breast cancer mortality"),
  textOutput("estimate"),
  plotlyOutput("curve", height = "480px"),
  p("Model: county mortality ~ mammography + median household income + uninsured prevalence.",
    class = "text-muted")
)

server <- function(input, output, session) {
  scenario <- reactive({
    new <- tibble(pl_MAMMOUSE = input$screen,
                  median_income = median(breast$median_income),
                  uninsured = median(breast$uninsured))
    as.data.frame(predict(model, newdata = new, interval = "prediction"))
  })
  output$estimate <- renderText({
    p <- scenario()
    sprintf("%.1f deaths per 100,000 (95%% prediction interval %.1f to %.1f)",
            p$fit, p$lwr, p$upr)
  })
  output$curve <- renderPlotly({
    grid <- tibble(pl_MAMMOUSE = seq(screen_range[1], screen_range[2], length.out = 80),
                   median_income = median(breast$median_income),
                   uninsured = median(breast$uninsured))
    pred <- as.data.frame(predict(model, newdata = grid, interval = "confidence"))
    grid <- bind_cols(grid, pred)
    plot_ly(grid, x = ~pl_MAMMOUSE) |>
      add_ribbons(ymin = ~lwr, ymax = ~upr, line = list(color = "transparent"),
                  fillcolor = "rgba(40,120,181,.20)", name = "95% confidence interval") |>
      add_lines(y = ~fit, line = list(color = "#146B66", width = 3), name = "Mean model estimate") |>
      add_markers(data = tibble(screen = input$screen,
                                estimate = scenario()$fit),
                  x = ~screen, y = ~estimate, marker = list(color = "#4A202A", size = 11),
                  name = "Selected scenario") |>
      layout(xaxis = list(title = "Mammography prevalence (%)"),
             yaxis = list(title = "Predicted mortality per 100,000"),
             legend = list(orientation = "h", y = -0.2))
  })
}

shinyApp(ui, server)
