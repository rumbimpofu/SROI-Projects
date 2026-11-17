# ==============================================================================
# SROI Monte Carlo Dashboard (Shiny)
# ------------------------------------------------------------------------------
# Run with:  shiny::runApp("app.R")   (or click "Run App" in RStudio)
# Needs:     install.packages(c("shiny", "tidyverse"))
# All default numbers are illustrative placeholders - replace with your own.
# ==============================================================================

library(shiny)
library(tidyverse)

# ------------------------------------------------------------------------------
# Simulation helpers
# ------------------------------------------------------------------------------
rtri <- function(n, min, mode, max) {
  if (max == min) return(rep(min, n))
  u  <- runif(n)
  fc <- (mode - min) / (max - min)
  ifelse(
    u < fc,
    min + sqrt(u * (max - min) * (mode - min)),
    max - sqrt((1 - u) * (max - min) * (max - mode))
  )
}

pv_factor <- function(duration, dropoff, rate) {
  years <- seq_len(duration)
  sum((1 - dropoff)^(years - 1) / (1 + rate)^years)
}

simulate_outcome <- function(outcome, participants,
                             proxy_min, proxy_mode, proxy_max,
                             dw_min, dw_mode, dw_max,
                             attr_min, attr_mode, attr_max,
                             duration, dropoff, n, rate) {
  tibble(
    sim         = seq_len(n),
    outcome     = outcome,
    proxy       = rtri(n, proxy_min, proxy_mode, proxy_max),
    deadweight  = rtri(n, dw_min,    dw_mode,    dw_max),
    attribution = rtri(n, attr_min,  attr_mode,  attr_max),
    pv          = pv_factor(duration, dropoff, rate)
  ) |>
    mutate(value = participants * proxy * (1 - deadweight) * attribution * pv)
}

# ------------------------------------------------------------------------------
# Default (illustrative) outcomes - 3 rows; edit these or change in the app
# ------------------------------------------------------------------------------
default_outcomes <- tribble(
  ~outcome,                   ~participants, ~proxy_min, ~proxy_mode, ~proxy_max,
  ~dw_min, ~dw_mode, ~dw_max, ~attr_min, ~attr_mode, ~attr_max, ~duration, ~dropoff,
  "Improved employment",       60,           6000,       9000,        12000,
  0.15,    0.25,     0.40,    0.60,      0.75,       0.90,       3,         0.30,
  "Better mental health",      80,           800,        1500,        2500,
  0.20,    0.30,     0.45,    0.50,      0.65,       0.80,       2,         0.40,
  "Reduced social isolation",  100,          300,        600,         1000,
  0.10,    0.20,     0.35,    0.50,      0.70,       0.85,       2,         0.50
)

n_outcomes <- nrow(default_outcomes)

# Build the input widgets for one outcome
outcome_inputs <- function(i) {
  d <- default_outcomes[i, ]
  id <- function(x) paste0(x, "_", i)
  tagList(
    h4(paste("Outcome", i)),
    fluidRow(
      column(4, textInput(id("outcome"), "Name", d$outcome)),
      column(2, numericInput(id("participants"), "Participants", d$participants, min = 0)),
      column(3, numericInput(id("duration"), "Duration (years)", d$duration, min = 1, step = 1)),
      column(3, numericInput(id("dropoff"), "Yearly drop-off (0-1)", d$dropoff, min = 0, max = 1, step = 0.05))
    ),
    fluidRow(
      column(4, strong("Financial proxy ($/person/yr)"),
             fluidRow(
               column(4, numericInput(id("proxy_min"),  "Min",  d$proxy_min)),
               column(4, numericInput(id("proxy_mode"), "Mode", d$proxy_mode)),
               column(4, numericInput(id("proxy_max"),  "Max",  d$proxy_max)))),
      column(4, strong("Deadweight (0-1)"),
             fluidRow(
               column(4, numericInput(id("dw_min"),  "Min",  d$dw_min,  min = 0, max = 1, step = 0.05)),
               column(4, numericInput(id("dw_mode"), "Mode", d$dw_mode, min = 0, max = 1, step = 0.05)),
               column(4, numericInput(id("dw_max"),  "Max",  d$dw_max,  min = 0, max = 1, step = 0.05)))),
      column(4, strong("Attribution (0-1)"),
             fluidRow(
               column(4, numericInput(id("attr_min"),  "Min",  d$attr_min,  min = 0, max = 1, step = 0.05)),
               column(4, numericInput(id("attr_mode"), "Mode", d$attr_mode, min = 0, max = 1, step = 0.05)),
               column(4, numericInput(id("attr_max"),  "Max",  d$attr_max,  min = 0, max = 1, step = 0.05))))
    ),
    hr()
  )
}

# Small "KPI card" helper
kpi <- function(title, value, sub = NULL) {
  div(
    style = "background:#f5f7fa; border-left:5px solid #4C78A8; border-radius:6px;
             padding:12px 16px; margin-bottom:12px;",
    div(style = "font-size:13px; color:#666;", title),
    div(style = "font-size:28px; font-weight:600;", value),
    if (!is.null(sub)) div(style = "font-size:12px; color:#888;", sub)
  )
}

# ------------------------------------------------------------------------------
# UI
# ------------------------------------------------------------------------------
ui <- fluidPage(
  titlePanel("Probabilistic SROI Dashboard"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      numericInput("investment", "Total investment ($)", 100000, min = 1, step = 5000),
      sliderInput("n_sims", "Number of simulations", min = 1000, max = 50000,
                  value = 10000, step = 1000),
      sliderInput("discount", "Discount rate", min = 0, max = 0.10,
                  value = 0.035, step = 0.005),
      numericInput("seed", "Random seed", 42),
      actionButton("run", "Run simulation", class = "btn-primary", width = "100%"),
      br(), br(),
      downloadButton("download", "Download simulations (CSV)", style = "width:100%;"),
      br(), br(),
      helpText("Each uncertain input is drawn from a triangular distribution",
               "(min / most likely / max). Edit the assumptions in the",
               "'Assumptions' tab, then click Run.")
    ),
    mainPanel(
      width = 9,
      fluidRow(
        column(3, uiOutput("kpi_median")),
        column(3, uiOutput("kpi_interval")),
        column(3, uiOutput("kpi_mean")),
        column(3, uiOutput("kpi_prob"))
      ),
      tabsetPanel(
        tabPanel("Distribution", br(), plotOutput("density_plot", height = "420px")),
        tabPanel("Outcome breakdown", br(),
                 plotOutput("breakdown_plot", height = "320px"),
                 tableOutput("breakdown_table")),
        tabPanel("Sensitivity", br(), plotOutput("sens_plot", height = "380px"),
                 helpText("Spearman correlation between each outcome's simulated value",
                          "and total SROI. Higher = more of the overall uncertainty.")),
        tabPanel("Assumptions", br(), lapply(seq_len(n_outcomes), outcome_inputs))
      )
    )
  )
)

# ------------------------------------------------------------------------------
# Server
# ------------------------------------------------------------------------------
server <- function(input, output, session) {
  
  # Read the assumption inputs back into a tibble
  get_outcomes <- function() {
    map_dfr(seq_len(n_outcomes), function(i) {
      g <- function(x) input[[paste0(x, "_", i)]]
      tibble(
        outcome = g("outcome"), participants = g("participants"),
        proxy_min = g("proxy_min"), proxy_mode = g("proxy_mode"), proxy_max = g("proxy_max"),
        dw_min = g("dw_min"), dw_mode = g("dw_mode"), dw_max = g("dw_max"),
        attr_min = g("attr_min"), attr_mode = g("attr_mode"), attr_max = g("attr_max"),
        duration = g("duration"), dropoff = g("dropoff")
      )
    })
  }
  
  sim <- eventReactive(input$run, {
    outcomes <- get_outcomes()
    
    # Basic validation
    validate(
      need(!anyNA(outcomes), "Please fill in every assumption field."),
      need(all(outcomes$proxy_min <= outcomes$proxy_mode & outcomes$proxy_mode <= outcomes$proxy_max),
           "Financial proxy must satisfy min <= mode <= max."),
      need(all(outcomes$dw_min <= outcomes$dw_mode & outcomes$dw_mode <= outcomes$dw_max),
           "Deadweight must satisfy min <= mode <= max."),
      need(all(outcomes$attr_min <= outcomes$attr_mode & outcomes$attr_mode <= outcomes$attr_max),
           "Attribution must satisfy min <= mode <= max."),
      need(all(outcomes$duration >= 1), "Duration must be at least 1 year."),
      need(input$investment > 0, "Investment must be greater than 0.")
    )
    
    set.seed(input$seed)
    long <- pmap(outcomes, simulate_outcome, n = input$n_sims, rate = input$discount) |>
      list_rbind()
    
    total <- long |>
      group_by(sim) |>
      summarise(total_value = sum(value), .groups = "drop") |>
      mutate(sroi = total_value / input$investment)
    
    list(long = long, total = total)
  }, ignoreNULL = FALSE)
  
  stats <- reactive({
    s <- sim()$total$sroi
    list(
      median = median(s), mean = mean(s),
      lo = quantile(s, 0.025), hi = quantile(s, 0.975),
      p1 = mean(s > 1)
    )
  })
  
  # KPI cards
  output$kpi_median   <- renderUI(kpi("Median SROI", sprintf("$%.2f", stats()$median), "per $1 invested"))
  output$kpi_interval <- renderUI(kpi("95% interval", sprintf("$%.2f - $%.2f", stats()$lo, stats()$hi)))
  output$kpi_mean     <- renderUI(kpi("Mean SROI", sprintf("$%.2f", stats()$mean)))
  output$kpi_prob     <- renderUI(kpi("P(SROI > $1)", sprintf("%.1f%%", 100 * stats()$p1), "chance of breaking even"))
  
  # Distribution plot
  output$density_plot <- renderPlot({
    st <- stats()
    ggplot(sim()$total, aes(x = sroi)) +
      geom_density(fill = "#4C78A8", alpha = 0.5, colour = "#2F4B7C") +
      geom_vline(xintercept = st$median, linewidth = 1) +
      geom_vline(xintercept = c(st$lo, st$hi), linetype = "dashed", colour = "firebrick") +
      geom_vline(xintercept = 1, linetype = "dotted", colour = "grey30") +
      labs(
        title = "Distribution of Social Return on Investment",
        subtitle = "Solid = median | dashed = 95% interval | dotted = break-even ($1)",
        x = "SROI ($ of social value per $1 invested)", y = "Density"
      ) +
      theme_minimal(base_size = 14)
  })
  
  # Outcome breakdown
  breakdown <- reactive({
    sim()$long |>
      group_by(outcome) |>
      summarise(
        mean_value   = mean(value),
        lower_95     = quantile(value, 0.025),
        upper_95     = quantile(value, 0.975),
        .groups = "drop"
      ) |>
      mutate(share = mean_value / sum(mean_value))
  })
  
  output$breakdown_plot <- renderPlot({
    ggplot(breakdown(), aes(x = reorder(outcome, mean_value), y = mean_value)) +
      geom_col(fill = "#54A24B") +
      geom_errorbar(aes(ymin = lower_95, ymax = upper_95), width = 0.2) +
      coord_flip() +
      scale_y_continuous(labels = scales::label_dollar()) +
      labs(title = "Social value by outcome (mean with 95% interval)",
           x = NULL, y = "Present value ($)") +
      theme_minimal(base_size = 14)
  })
  
  output$breakdown_table <- renderTable({
    breakdown() |>
      transmute(
        Outcome = outcome,
        `Mean value ($)` = format(round(mean_value), big.mark = ","),
        `Lower 95% ($)`  = format(round(lower_95),  big.mark = ","),
        `Upper 95% ($)`  = format(round(upper_95),  big.mark = ","),
        `Share of total` = scales::percent(share, accuracy = 0.1)
      )
  })
  
  # Sensitivity
  output$sens_plot <- renderPlot({
    sensitivity <- sim()$long |>
      select(sim, outcome, value) |>
      pivot_wider(names_from = outcome, values_from = value) |>
      left_join(select(sim()$total, sim, sroi), by = "sim") |>
      select(-sim) |>
      summarise(across(-sroi, ~ cor(.x, sroi, method = "spearman"))) |>
      pivot_longer(everything(), names_to = "outcome", values_to = "correlation")
    
    ggplot(sensitivity, aes(x = reorder(outcome, correlation), y = correlation)) +
      geom_col(fill = "#F58518") +
      coord_flip() +
      labs(title = "Which outcomes drive SROI uncertainty?",
           x = NULL, y = "Spearman correlation with total SROI") +
      theme_minimal(base_size = 14)
  })
  
  # Download
  output$download <- downloadHandler(
    filename = function() paste0("sroi_simulations_", Sys.Date(), ".csv"),
    content  = function(file) write_csv(sim()$total, file)
  )
}

shinyApp(ui, server)