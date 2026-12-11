library(shiny)
library(bslib)
library(tidyverse)
library(plotly)

base_dir <- if (dir.exists("data")) "data" else file.path("..", "..", "data", "processed")

factor_choices <- c(
  "Mammography screening (%)"   = "pl_MAMMOUSE",
  "Colorectal screening (%)"    = "pl_COLON_SCREEN",
  "Adult smoking (%)"           = "smoking",
  "Median household income ($)" = "median_income",
  "Uninsured (%)"               = "uninsured",
  "Adult obesity (%)"           = "obesity",
  "Rural population (%)"        = "pct_rural"
)

# Palette: Okabe-Ito colors, distinguishable under common forms of color blindness
# and dark enough to read on a white background
region_pal <- c(Northeast = "#0072B2", `North Central` = "#E69F00",
                South = "#009E73", West = "#CC79A7")
region_symbols <- c(Northeast = "circle", `North Central` = "square",
                    South = "diamond", West = "triangle-up")
# High-burden counties stand out in vermillion; everything else recedes to gray
burden_pal <- c(`High-burden` = "#D55E00", `Other counties` = "#8C8C8C")
bar_col <- "#3B6F91"

dat <- read_csv(file.path(base_dir, "county_joined.csv"),
                col_types = cols(fips = col_character()), show_col_types = FALSE) |>
  filter(state != "CT")   # Connecticut's planning regions do not match county data

rates <- read_csv(file.path(base_dir, "cancer_by_county_site.csv"),
                  col_types = cols(fips = col_character()), show_col_types = FALSE) |>
  inner_join(dat |> select(fips, county, state, region, population, all_of(unname(factor_choices))),
             by = "fips")

site_choices <- rates |> filter(is.finite(rate)) |> distinct(site) |> arrange(site) |> pull(site)

summarise_set <- function(d, label, xvar, cutoff, min_n = 10) {
  xv <- d[[xvar]]
  r  <- if (sum(is.finite(xv)) >= min_n) round(cor(d$rate, xv, use = "complete.obs"), 2) else NA
  tibble(
    Counties                        = as.character(nrow(d)),
    `Median rate`                   = sprintf("%.1f", median(d$rate)),
    `Lowest / highest`              = paste(round(min(d$rate), 1), "/", round(max(d$rate), 1)),
    `Correlation with chosen factor` = ifelse(is.na(r), "n/a", sprintf("%.2f", r)),
    `% high-burden`                 = if (is.na(cutoff)) "n/a" else paste0(round(100 * mean(d$rate >= cutoff)), "%")
  ) |> mutate(Group = label, .before = 1)
}

ui <- page_sidebar(
  title = "Cancer Explorer",
  sidebar = sidebar(
    width = 320,
    selectInput("site", "Cancer site", choices = site_choices, selected = "Lung and Bronchus"),
    selectInput("outcome", "Outcome", choices = c("Mortality", "Incidence")),
    selectInput("state", "State", choices = c("All states", sort(unique(dat$state)))),
    sliderInput("n", "Counties to rank", min = 10, max = 50, value = 25, step = 5),
    sliderInput("minpop", "Minimum county population", min = 0, max = 100000, value = 0, step = 5000,
                sep = ","),
    selectInput("xvar", "Compare against", choices = factor_choices, selected = "pl_MAMMOUSE"),
    sliderInput("pct", "High-burden cutoff (percentile among counties matching filters)",
                min = 50, max = 95, value = 90, step = 5, post = "th"),
    radioButtons("colorby", "Color scatter points by",
                 choices = c("Census region" = "region", "High-burden status" = "high")),
    helpText("USCS age-adjusted county rates. Suppressed values are excluded. Rates for small",
             "counties are unstable, so raise the minimum population to see steadier rankings.",
             "Screening estimates (PLACES, 2022) are missing for a few counties.")
  ),
  h4(textOutput("caption")),
  navset_card_tab(
    nav_panel("Top counties",
              plotlyOutput("ranking", height = "620px"),
              helpText("Bar color = Census region.")),
    nav_panel("Compare with a community factor",
              plotlyOutput("scatter", height = "540px"),
              helpText("Hover over a point for county details.",
                       "Point size shows county population (log scale): small counties",
                       "have noisier rates, so look for where the large points sit.",
                       "Marker shape also shows Census region.",
                       "The dashed line is the high-burden cutoff."),
              helpText(textOutput("scatter_note"))),
    nav_panel("High-burden profile",
              uiOutput("hb_text"),
              layout_columns(
                col_widths = c(6, 6),
                plotlyOutput("hb_factor", height = "420px"),
                plotlyOutput("hb_region", height = "420px")
              ))
  ),
  tableOutput("summary"),
  helpText(textOutput("window"))
)

server <- function(input, output, session) {
  
  xlab <- reactive(names(factor_choices)[factor_choices == input$xvar])
  
# Filtered data & user-defined cutoff 
  filtered <- reactive({
    x <- rates |> filter(site == input$site, event_type == input$outcome,
                         is.finite(rate), population >= input$minpop)
    if (input$state != "All states") x <- x |> filter(state == input$state)
    validate(need(nrow(x) > 0, "No published county rates for this selection. Try another site, outcome, state, or a lower population minimum."))
    x |> arrange(desc(rate))
  })
  
  # Lenient cutoff: NA when fewer than 20 counties match, so the scatter and the
  # summary table still work for small states instead of failing.
  cutoff_safe <- reactive({
    x <- filtered()
    if (nrow(x) < 20) NA_real_ else quantile(x$rate, input$pct / 100, names = FALSE)
  })

  # Strict cutoff: used by the high-burden profile, which needs enough counties.
  cutoff <- reactive({
    x <- filtered()
    validate(need(nrow(x) >= 20, "Fewer than 20 counties match these filters, so a percentile cutoff is not meaningful. Try a lower population minimum or all states."))
    cutoff_safe()
  })

  output$scatter_note <- renderText({
    x <- tryCatch(filtered(), error = function(e) NULL)
    if (!is.null(x) && nrow(x) < 20)
      "Fewer than 20 counties match these filters, so the percentile cutoff is hidden and points are colored by region."
    else ""
  })
  
  output$caption <- renderText(paste(input$outcome, "by county:", input$site))
  output$window  <- renderText(paste("Reference window:",
                                     if (input$outcome == "Incidence") "2019\u20132023" else "2020\u20132024"))
  
  # Tab 1: ranking
  output$ranking <- renderPlotly({
    x <- filtered() |> slice_head(n = input$n) |>
      mutate(locality = paste(county, state, sep = ", "),
             locality = factor(locality, levels = rev(locality)),
             tip = paste0(locality, "<br>Rate: ", round(rate, 1), " per 100,000",
                          "<br>Population: ", format(population, big.mark = ","),
                          "<br>", region))
    plot_ly(x, x = ~rate, y = ~locality, color = ~region, colors = region_pal,
            type = "bar", orientation = "h", text = ~tip, hoverinfo = "text") |>
      layout(barmode = "overlay",
             xaxis = list(title = "Age-adjusted rate per 100,000"),
             yaxis = list(title = "", categoryorder = "array",
                          categoryarray = levels(x$locality)),
             legend = list(title = list(text = "Census region")),
             margin = list(l = 170))
  })
  
  # Tab 2: scatter
  output$scatter <- renderPlotly({
    cut <- cutoff_safe()
    has_cut <- is.finite(cut)
    use_high <- input$colorby == "high" && has_cut
    x <- filtered() |> mutate(xval = .data[[input$xvar]],
                              region_shape = factor(region, levels = names(region_symbols))) |>
      filter(is.finite(xval))
    validate(need(nrow(x) >= 10, "Fewer than 10 counties have both a published rate and this community factor."))
    x <- x |> mutate(
      grp = if (use_high) ifelse(rate >= cut, "High-burden", "Other counties") else region,
      tip = paste0(county, ", ", state,
                   "<br>Rate: ", round(rate, 1), " per 100,000",
                   "<br>", xlab(), ": ", round(xval, 1),
                   "<br>Population: ", format(population, big.mark = ","),
                   "<br>Region: ", region))
    pal <- if (use_high) burden_pal else region_pal
    cut_shapes <- if (has_cut) list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                                         yref = "y", y0 = cut, y1 = cut,
                                         line = list(color = "#333333", dash = "dash", width = 1))) else list()
    cut_notes <- if (has_cut) list(list(xref = "paper", x = 1, xanchor = "right",
                                        yref = "y", y = cut, yanchor = "bottom",
                                        text = paste0(input$pct, "th percentile cutoff"),
                                        showarrow = FALSE, font = list(size = 11))) else list()
    fit <- lm(rate ~ xval, data = x)
    line_df <- tibble(xval = range(x$xval))
    line_df$fit <- predict(fit, line_df)
    
    plot_ly(x, x = ~xval, y = ~rate, color = ~grp, colors = pal,
            symbol = ~region_shape, symbols = unname(region_symbols),
            size = ~log10(population), sizes = c(4, 22),
            type = "scatter", mode = "markers",
            text = ~tip, hoverinfo = "text",
            marker = list(opacity = 0.6, line = list(color = "white", width = 0.5))) |>
      add_lines(data = line_df, x = ~xval, y = ~fit, inherit = FALSE,
                name = "Linear fit", line = list(color = "#333333", width = 1.5),
                hoverinfo = "skip") |>
      layout(xaxis = list(title = xlab()),
             yaxis = list(title = paste(input$outcome, "rate per 100,000")),
             legend = list(orientation = "h", y = -0.2),
             shapes = cut_shapes,
             annotations = cut_notes) |>
      config(displaylogo = FALSE)
  })
  
  # Tab 3: who is high-burden?
  hb_data <- reactive({
    cut <- cutoff()
    filtered() |> mutate(xval = .data[[input$xvar]], high = rate >= cut)
  })
  
  output$hb_text <- renderUI({
    d <- hb_data()
    q_data <- d |> filter(is.finite(xval))
    validate(need(nrow(q_data) >= 20, "Too few counties have this community factor to split into quartiles."))
    factor_name <- tolower(trimws(strsplit(xlab(), "(", fixed = TRUE)[[1]][1]))
    factor_term <- if (factor_name == "uninsured") "uninsured rate" else factor_name
    expected <- 100 * mean(q_data$high)
    n_factor <- nrow(q_data)
    n_high_factor <- sum(q_data$high)
    top_share <- 100 - input$pct
    expected_ratio <- if (expected < 10) {
      paste0(round(expected), " in 100")
    } else {
      paste0(round(expected / 10), " in 10")
    }
    q <- q_data |>
      mutate(qt = ntile(xval, 4)) |>
      group_by(qt) |>
      summarise(n = n(), share = 100 * mean(high), .groups = "drop")
    group_sizes <- paste0(min(q$n), " to ", max(q$n))
    gap_note <- if (max(q$n) <= 10) {
      paste0("With only ", group_sizes, " counties per group, small gaps aren't meaningful.")
    } else if (max(q$n) < 30) {
      paste0("With ", group_sizes, " counties per group, small gaps may be due to chance.")
    } else {
      "These county-level patterns are descriptive and don't show cause and effect."
    }

    first_paragraph <- paste0(
      "A county is high-burden if its ", tolower(input$site), " ", tolower(input$outcome),
      " rate is in the top ", top_share, "% of counties matching the current filters. Of the ",
      format(n_factor, big.mark = ","), " counties with ", factor_term,
      " data, ", format(n_high_factor, big.mark = ","), " are high-burden, about ", expected_ratio, "."
    )
    second_paragraph <- paste0(
      "If the ", factor_term, " and high-burden status were unrelated, each quartile would also be about ",
      expected_ratio, " high-burden (dashed line). ", gap_note
    )
    tagList(tags$p(first_paragraph), tags$p(second_paragraph))
  })
  
  output$hb_factor <- renderPlotly({
    d <- hb_data() |> filter(is.finite(xval))
    validate(need(nrow(d) >= 20, "Too few counties have this community factor to split into quartiles."))
    base <- 100 * mean(d$high)
    lv <- c("Q1 (lowest)", "Q2", "Q3", "Q4 (highest)")
    q <- d |> mutate(qt = factor(lv[ntile(xval, 4)], levels = lv)) |>
      group_by(qt) |>
      summarise(n = n(), n_high = sum(high), share = 100 * mean(high),
                lo = min(xval), hi = max(xval), .groups = "drop") |>
      mutate(tip = paste0(qt, ": ", round(lo, 1), " to ", round(hi, 1),
                          "<br>", n_high, " of ", n, " counties high-burden (", round(share), "%)"))
    plot_ly(q, x = ~qt, y = ~share, type = "bar", marker = list(color = bar_col),
            text = ~tip, textposition = "none", hoverinfo = "text") |>
      layout(xaxis = list(title = paste(xlab(), "- quartile (counties with factor data)")),
             yaxis = list(title = "% of counties that are high-burden",
                          range = c(0, max(c(q$share, base)) * 1.2)),
             shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                                yref = "y", y0 = base, y1 = base,
                                line = list(color = "#333333", dash = "dash", width = 1.5))),
             annotations = list(list(xref = "paper", x = 1, xanchor = "right", yref = "y",
                                     y = base, yanchor = "bottom", showarrow = FALSE,
                                     text = paste0("Expected if no association (", sprintf("%.2f", base), "%)"),
                                     font = list(size = 11))))
  })
  
  output$hb_region <- renderPlotly({
    d <- hb_data() |> filter(!is.na(region))
    base <- 100 * mean(d$high)
    r <- d |> group_by(region) |>
      summarise(n = n(), n_high = sum(high), share = 100 * mean(high), .groups = "drop") |>
      mutate(tip = paste0(region, "<br>", n_high, " of ", n, " counties high-burden (", round(share), "%)"))
    plot_ly(r, x = ~region, y = ~share, color = ~region, colors = region_pal, type = "bar",
            text = ~tip, textposition = "none", hoverinfo = "text") |>
      layout(showlegend = FALSE,
             xaxis = list(title = "Census region"),
             yaxis = list(title = "% of counties that are high-burden",
                          range = c(0, max(c(r$share, base)) * 1.2)),
             shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                                yref = "y", y0 = base, y1 = base,
                                line = list(color = "#333333", dash = "dash", width = 1.5))))
  })
  
  # Summary
  output$summary <- renderTable({
    summarise_set(filtered(), "All counties matching filters", input$xvar, cutoff_safe())
  }, bordered = TRUE, na = "n/a")
}

shinyApp(ui, server)
