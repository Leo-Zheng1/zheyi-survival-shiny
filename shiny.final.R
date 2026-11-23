# Load required packages
library(shiny)
library(shinythemes)
library(DT)
library(ggplot2)
library(survival)
library(dplyr)
library(shinyjs)
library(readxl)
library(caret)
library(timeROC)

# ============================================================================
# Read data and build Cox model directly in Shiny
# ============================================================================
load_and_preprocess_data <- function() {
  data <- read_excel("C:\\Users\\23899\\Desktop\\data_clean1(1).xlsx", sheet = 1)
  all_data <- data %>%
    filter(`是否复发（0否1是2未知）` != 2,
           `是否死亡（0否1是2未知）` != 2)
  all_data$`是否死亡（0否1是2未知）` <- as.numeric(all_data$`是否死亡（0否1是2未知）`)
  all_data$`OS(月)` <- as.numeric(all_data$`OS(月)`)
  
  shap_features <- c(
    "放疗分组（0无1有2不详）",
    "年龄",
    "腋窝手术方式（0仅前哨1腋清2前+腋清）",
    "乳腺癌手术方式（1单切2保乳3改良根治4NSM）",
    "N分期",
    "患侧（1：左侧；2：右侧；3：双侧）",
    "病理分期(1:IA/IB;2:IIA/IIB/ⅢA/ⅢB/ⅢC;3:Ⅳ)",
    "家族史（无0，有1，2未知）",
    "Ki67数值（%）"
  )
  
  analysis_vars <- c(shap_features, "OS(月)", "是否死亡（0否1是2未知）")
  all_data <- all_data[, intersect(colnames(all_data), analysis_vars)]
  
  categorical_vars <- c(
    "患侧（1：左侧；2：右侧；3：双侧）",
    "乳腺癌手术方式（1单切2保乳3改良根治4NSM）",
    "腋窝手术方式（0仅前哨1腋清2前+腋清）",
    "家族史（无0，有1，2未知）",
    "放疗分组（0无1有2不详）"
  )
  continuous_vars <- c(
    "年龄", "Ki67数值（%）", "N分期",
    "病理分期(1:IA/IB;2:IIA/IIB/ⅢA/ⅢB/ⅢC;3:Ⅳ)"
  )
  
  for (var in categorical_vars) {
    if (var %in% colnames(all_data)) all_data[[var]] <- factor(all_data[[var]])
  }
  for (var in continuous_vars) {
    if (var %in% colnames(all_data)) all_data[[var]] <- as.numeric(as.character(all_data[[var]]))
  }
  
  all_data <- na.omit(all_data)
  
  list(data = all_data, shap_features = shap_features,
       categorical_vars = categorical_vars, continuous_vars = continuous_vars)
}

# ============================================================================
# Split data 7:3
# ============================================================================
split_data <- function(all_data) {
  set.seed(43)
  train_indices <- createDataPartition(all_data$`是否死亡（0否1是2未知）`,
                                       p = 0.7, list = FALSE)
  list(train = all_data[train_indices, ], test = all_data[-train_indices, ])
}

# ============================================================================
# Fit Cox
# ============================================================================
fit_cox_model <- function(train_data, shap_features) {
  processed_vars <- sapply(shap_features, function(x) {
    if (grepl("[^a-zA-Z0-9._]", x)) paste0("`", x, "`") else x
  })
  formula_shap <- paste("Surv(`OS(月)`, `是否死亡（0否1是2未知）`) ~",
                        paste(processed_vars, collapse = " + "))
  coxph(as.formula(formula_shap), data = train_data)
}

# ============================================================================
# Baseline survival
# ============================================================================
calculate_baseline_survival <- function(cox_model, train_data) {
  breast_levels <- levels(train_data$`乳腺癌手术方式（1单切2保乳3改良根治4NSM）`)
  ax_levels     <- levels(train_data$`腋窝手术方式（0仅前哨1腋清2前+腋清）`)
  side_levels   <- levels(train_data$`患侧（1：左侧；2：右侧；3：双侧）`)
  family_levels <- levels(train_data$`家族史（无0，有1，2未知）`)
  radio_levels  <- levels(train_data$`放疗分组（0无1有2不详）`)
  
  baseline_patient <- data.frame(
    `放疗分组（0无1有2不详）` = factor(0, levels = radio_levels),
    `年龄` = 1,
    `腋窝手术方式（0仅前哨1腋清2前+腋清）` = factor(0, levels = ax_levels),
    `乳腺癌手术方式（1单切2保乳3改良根治4NSM）` = factor(1, levels = breast_levels),
    `N分期` = 0,
    `患侧（1：左侧；2：右侧；3：双侧）` = factor(1, levels = side_levels),
    `病理分期(1:IA/IB;2:IIA/IIB/ⅢA/ⅢB/ⅢC;3:Ⅳ)` = 1,
    `家族史（无0，有1，2未知）` = factor(0, levels = family_levels),
    `Ki67数值（%）` = 1,
    check.names = FALSE
  )
  
  baseline_surv <- survfit(cox_model, newdata = baseline_patient)
  baseline_df <- data.frame(time = baseline_surv$time, surv = baseline_surv$surv)
  rbind(data.frame(time = 0, surv = 1), baseline_df)
}

# ============================================================================
# Model performance
# ============================================================================
calculate_model_performance <- function(cox_model, train_data, test_data) {
  train_c_index <- summary(cox_model)$concordance[1]
  test_c_index  <- concordance(cox_model, newdata = test_data)$concordance
  train_lp <- predict(cox_model, newdata = train_data, type = "lp")
  test_lp  <- predict(cox_model, newdata = test_data,  type = "lp")
  
  auc_3yr_train <- NA; auc_3yr_test <- NA
  auc_5yr_train <- NA; auc_5yr_test <- NA
  
  tryCatch({
    auc_3yr_train <- timeROC(T = train_data$`OS(月)`,
                             delta = train_data$`是否死亡（0否1是2未知）`,
                             marker = train_lp, cause = 1, times = 36, weighting = "marginal")$AUC[2]
  }, error = function(e) {})
  tryCatch({
    auc_3yr_test <- timeROC(T = test_data$`OS(月)`,
                            delta = test_data$`是否死亡（0否1是2未知）`,
                            marker = test_lp, cause = 1, times = 36, weighting = "marginal")$AUC[2]
  }, error = function(e) {})
  tryCatch({
    auc_5yr_train <- timeROC(T = train_data$`OS(月)`,
                             delta = train_data$`是否死亡（0否1是2未知）`,
                             marker = train_lp, cause = 1, times = 60, weighting = "marginal")$AUC[2]
  }, error = function(e) {})
  tryCatch({
    auc_5yr_test <- timeROC(T = test_data$`OS(月)`,
                            delta = test_data$`是否死亡（0否1是2未知）`,
                            marker = test_lp, cause = 1, times = 60, weighting = "marginal")$AUC[2]
  }, error = function(e) {})
  
  list(train_c_index = train_c_index, test_c_index = test_c_index,
       auc_3yr_train = auc_3yr_train, auc_3yr_test = auc_3yr_test,
       auc_5yr_train = auc_5yr_train, auc_5yr_test = auc_5yr_test)
}

# ============================================================================
# Extract coefficients
# ============================================================================
extract_coefficients <- function(cox_model) {
  s <- summary(cox_model)
  data.frame(
    Variable    = rownames(s$coefficients),
    Coefficient = round(s$coefficients[, "coef"], 4),
    HR          = round(s$conf.int[, "exp(coef)"], 4),
    CI_lower    = round(s$conf.int[, "lower .95"], 4),
    CI_upper    = round(s$conf.int[, "upper .95"], 4),
    p_value     = round(s$coefficients[, "Pr(>|z|)"], 4)
  )
}

# ============================================================================
# Individual survival
# ============================================================================
calculate_individual_survival <- function(hr, baseline_df) {
  df <- baseline_df
  df$surv <- baseline_df$surv^hr
  df$hr <- hr
  df
}

# ============================================================================
# Hazard ratio from inputs
# ============================================================================
calculate_hr <- function(input) {
  risk_score <- 0
  risk_score <- risk_score + (as.numeric(input$age) - 1) * 0.7595
  risk_score <- risk_score + (as.numeric(input$n_stage) - 0) * 0.4254
  risk_score <- risk_score + (as.numeric(input$path_stage) - 1) * 0.9368
  risk_score <- risk_score + (as.numeric(input$ki67) - 1) * 0.8398
  
  radio_val <- as.numeric(input$radiotherapy)
  if (radio_val == 1) risk_score <- risk_score + 0.1625
  else if (radio_val == 2) risk_score <- risk_score + 0.2372
  
  family_val <- as.numeric(input$family_history)
  if (family_val == 1) risk_score <- risk_score + (-0.8402)
  else if (family_val == 2) risk_score <- risk_score + 1.2290
  
  br_val <- as.numeric(input$breast_surgery)
  if (br_val == 2) risk_score <- risk_score + (-0.3494)
  else if (br_val == 3) risk_score <- risk_score + 0.0724
  
  ax_val <- as.numeric(input$ax_surgery)
  if (ax_val == 1) risk_score <- risk_score + 0.2030
  else if (ax_val == 2) risk_score <- risk_score + (-0.2498)
  
  if (as.numeric(input$side) == 2) risk_score <- risk_score + (-0.0356)
  
  exp(risk_score)
}

# ============================================================================
# Monthly survival data (step function)
# ============================================================================
generate_monthly_data <- function(step_data, max_time = 72) {
  all_times <- 0:max_time
  surv_at_times <- sapply(all_times, function(t) {
    valid_times <- step_data$time[step_data$time <= t]
    if (length(valid_times) == 0) return(1)
    last_time <- max(valid_times)
    step_data$surv[step_data$time == last_time]
  })
  data.frame(time = all_times, surv = surv_at_times)
}

# ============================================================================
# Variable coding
# ============================================================================
variable_coding <- list(
  age = list(name = "Age",
             levels = c("<40 years" = 1, "40-59 years" = 2, "60-74 years" = 3, ">74 years" = 4),
             baseline = 1),
  n_stage = list(name = "N stage",
                 levels = c("N0" = 0, "N1" = 1, "N2" = 2, "N3" = 3), baseline = 0),
  radiotherapy = list(name = "Radiotherapy",
                      levels = c("No" = 0, "Yes" = 1, "Unknown" = 2), baseline = 0),
  path_stage = list(name = "Pathological stage",
                    levels = c("Stage I" = 1, "Stage II/III" = 2), baseline = 1),
  ki67 = list(name = "Ki67 (%)",
              levels = c("Low (<20%)" = 1, "High (≥20%)" = 2), baseline = 1),
  family_history = list(name = "Family history",
                        levels = c("No" = 0, "Yes" = 1, "Unknown" = 2), baseline = 0),
  breast_surgery = list(name = "Breast surgery",
                        levels = c("Simple mastectomy" = 1, "Breast conserving" = 2,
                                   "Modified radical or NSM" = 3),
                        baseline = 1),
  ax_surgery = list(name = "Axillary surgery",
                    levels = c("SLNB" = 0, "ALND" = 1, "SLNB+ALND" = 2), baseline = 0),
  side = list(name = "Side", levels = c("Left" = 1, "Right" = 2), baseline = 1)
)

# ============================================================================
# UI
# ============================================================================
ui <- fluidPage(
  theme = shinytheme("cerulean"),
  useShinyjs(),
  tags$head(
    tags$style(HTML("
      .compact-select .selectize-control { margin-bottom: 5px; }
      .compact-select .form-group { margin-bottom: 8px; }
      .well { padding: 12px; margin-bottom: 10px; }
      h4 { margin-top: 5px; margin-bottom: 10px; }
    "))
  ),
  
  titlePanel("Triple-Negative Breast Cancer Cox Model Survival Prediction System"),
  
  sidebarLayout(
    sidebarPanel(
      width = 4,
      class = "compact-select",
      h4("Patient Characteristics",
         style = "color: #2c3e50; font-weight: bold; margin-top: 0;"),
      
      fluidRow(
        column(6, selectInput("age", "Age Group",
                              choices = variable_coding$age$levels, selected = 1)),
        column(6, selectInput("n_stage", "N Stage",
                              choices = variable_coding$n_stage$levels, selected = 0))
      ),
      fluidRow(
        column(6, selectInput("radiotherapy", "Radiotherapy",
                              choices = variable_coding$radiotherapy$levels, selected = 0)),
        column(6, selectInput("path_stage", "Pathological Stage",
                              choices = variable_coding$path_stage$levels, selected = 1))
      ),
      fluidRow(
        column(6, selectInput("ki67", "Ki67 (%)",
                              choices = variable_coding$ki67$levels, selected = 1)),
        column(6, selectInput("family_history", "Family History",
                              choices = variable_coding$family_history$levels, selected = 0))
      ),
      fluidRow(
        column(6, selectInput("breast_surgery", "Breast Surgery",
                              choices = variable_coding$breast_surgery$levels, selected = 1)),
        column(6, selectInput("ax_surgery", "Axillary Surgery",
                              choices = variable_coding$ax_surgery$levels, selected = 0))
      ),
      fluidRow(
        column(6, selectInput("side", "Side",
                              choices = variable_coding$side$levels, selected = 1))
      ),
      br(),
      actionButton("calculate", "Calculate Survival Probability",
                   class = "btn-primary btn-lg btn-block",
                   style = "margin-top: 5px; margin-bottom: 0;")
    ),
    
    mainPanel(
      width = 8,
      tabsetPanel(
        tabPanel("Survival Curve",
                 br(),
                 fluidRow(
                   column(12, wellPanel(plotOutput("surv_curve", height = "450px")))
                 ),
                 fluidRow(
                   column(4, wellPanel(
                     h4("1-Year Survival", style = "text-align: center; margin-top: 0; margin-bottom: 5px;"),
                     h3(textOutput("surv_1yr"),
                        style = "color: #27ae60; font-weight: bold; text-align: center;
                                 font-size: 24px; margin-top: 0; margin-bottom: 0;"))),
                   column(4, wellPanel(
                     h4("3-Year Survival", style = "text-align: center; margin-top: 0; margin-bottom: 5px;"),
                     h3(textOutput("surv_3yr"),
                        style = "color: #27ae60; font-weight: bold; text-align: center;
                                 font-size: 24px; margin-top: 0; margin-bottom: 0;"))),
                   column(4, wellPanel(
                     h4("5-Year Survival", style = "text-align: center; margin-top: 0; margin-bottom: 5px;"),
                     h3(textOutput("surv_5yr"),
                        style = "color: #f39c12; font-weight: bold; text-align: center;
                                 font-size: 24px; margin-top: 0; margin-bottom: 0;")))
                 )
        )
      )
    )
  )
)

# ============================================================================
# Server
# ============================================================================
server <- function(input, output, session) {
  
  values <- reactiveValues(
    cox_model = NULL, baseline_survival = NULL,
    train_data = NULL, test_data = NULL,
    coef_table = NULL, performance = NULL,
    data_loaded = FALSE, loading_error = NULL
  )
  
  observe({
    tryCatch({
      data_list <- load_and_preprocess_data()
      all_data <- data_list$data
      shap_features <- data_list$shap_features
      
      split <- split_data(all_data)
      train_data <- split$train
      test_data <- split$test
      
      cox_model <- fit_cox_model(train_data, shap_features)
      baseline_survival <- calculate_baseline_survival(cox_model, train_data)
      performance <- calculate_model_performance(cox_model, train_data, test_data)
      coef_table <- extract_coefficients(cox_model)
      
      values$cox_model <- cox_model
      values$baseline_survival <- baseline_survival
      values$train_data <- train_data
      values$test_data <- test_data
      values$coef_table <- coef_table
      values$performance <- performance
      values$data_loaded <- TRUE
      values$loading_error <- NULL
    }, error = function(e) {
      values$loading_error <- paste("Data loading error:", e$message)
      values$data_loaded <- FALSE
    })
  })
  
  output$loading_status <- renderText({
    if (is.null(values$loading_error)) {
      if (values$data_loaded) return("Model loaded successfully!") else return("Loading model...")
    } else values$loading_error
  })
  
  hr_val <- eventReactive(input$calculate, { calculate_hr(input) })
  
  individual_surv <- reactive({
    req(values$baseline_survival, hr_val())
    calculate_individual_survival(hr_val(), values$baseline_survival)
  })
  
  individual_monthly <- reactive({
    req(individual_surv())
    generate_monthly_data(individual_surv(), max_time = 72)   # ★ 72 个月
  })
  
  baseline_monthly <- reactive({
    req(values$baseline_survival)
    generate_monthly_data(values$baseline_survival, max_time = 72)   # ★ 72 个月
  })
  
  output$surv_1yr <- renderText({
    req(individual_monthly())
    surv <- individual_monthly()$surv[individual_monthly()$time == 12]
    if (length(surv) > 0) paste0(round(surv * 100, 1), "%") else "N/A"
  })
  output$surv_3yr <- renderText({
    req(individual_monthly())
    surv <- individual_monthly()$surv[individual_monthly()$time == 36]
    if (length(surv) > 0) paste0(round(surv * 100, 1), "%") else "N/A"
  })
  output$surv_5yr <- renderText({
    req(individual_monthly())
    surv <- individual_monthly()$surv[individual_monthly()$time == 60]
    if (length(surv) > 0) paste0(round(surv * 100, 1), "%") else "N/A"
  })
  
  output$surv_curve <- renderPlot({
    req(individual_monthly(), baseline_monthly(), hr_val(), values$baseline_survival)
    
    hr <- hr_val()
    indiv <- individual_monthly()
    baseline <- baseline_monthly()
    events <- values$baseline_survival
    
    # ★ 只标注 72 个月内的关键点
    key_times <- c(12, 24, 36, 48, 60, 72)
    indiv_key <- indiv[indiv$time %in% key_times, ]
    events_display <- events[events$time <= 72, ]
    if (nrow(events_display) > 0) {
      events_display <- events_display[seq(1, nrow(events_display), by = 3), ]
    }
    
    ggplot() +
      geom_line(data = indiv,
                aes(x = time, y = surv, color = "Individual patient"),
                linewidth = 1.2) +
      geom_line(data = baseline,
                aes(x = time, y = surv, color = "Baseline patient"),
                linewidth = 0.8, linetype = "dashed") +
      geom_point(data = events_display,
                 aes(x = time, y = surv),
                 color = "#7f8c8d", size = 1, alpha = 0.3) +
      geom_point(data = indiv_key,
                 aes(x = time, y = surv),
                 color = "#2980b9", size = 3) +
      geom_text(data = indiv_key,
                aes(x = time, y = surv,
                    label = paste0(round(surv * 100, 0), "%")),
                vjust = -1, size = 3.5, color = "#2980b9") +
      scale_color_manual(values = c("Individual patient" = "#2980b9",
                                    "Baseline patient" = "#7f8c8d")) +
      scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                         limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
      scale_x_continuous(limits = c(0, 72), breaks = seq(0, 72, 12)) +   # ★ 0–72
      labs(x = "Time (months)", y = "Survival Probability",
           title = "Individualized Survival Curve",
           subtitle = paste0("HR = ", round(hr, 3)),
           color = "") +
      theme_minimal(base_size = 14) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "gray", size = 12),
        legend.position = "bottom",
        panel.grid.minor = element_blank()
      )
  })
  
  observe({
    req(values$data_loaded)
    shinyjs::click("calculate")
  })
}

# ============================================================================
# Run app
# ============================================================================
shinyApp(ui = ui, server = server)