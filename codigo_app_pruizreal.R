library(shiny)
library(tidymodels)
library(ranger)

# Carga modelo y escalado

modelo <- readRDS("modelo_rf_final.rds")
escala <- readRDS("escala_age.rds")

# UI

ui <- fluidPage(
  titlePanel("Predicción del grado de glioma (LGG vs GBM)"),
  
  sidebarLayout(
    sidebarPanel(
      numericInput("age", "Edad (años)", value = 50, min = 1, max = 100),
      
      checkboxInput("IDH1", "IDH1 mutado", FALSE),
      checkboxInput("ATRX", "ATRX mutado", FALSE),
      checkboxInput("TP53", "TP53 mutado", FALSE),
      checkboxInput("CIC",  "CIC mutado",  FALSE),
      checkboxInput("PTEN", "PTEN mutado", FALSE),
      checkboxInput("EGFR", "EGFR mutado", FALSE),
      checkboxInput("IDH2", "IDH2 mutado", FALSE),
      
      actionButton("predict", "Predecir")
    ),
    
    mainPanel(
      h3("Resultado"),
      verbatimTextOutput("resultado"),
      h4("Probabilidad de GBM"),
      verbatimTextOutput("probabilidad")
    )
  )
)

# SERVER

server <- function(input, output) {
  
  datos_paciente <- eventReactive(input$predict, {
    
    validate(
      need(!is.na(input$age), "Debe introducir una edad."),
      need(input$age >= 1, "La edad no puede ser negativa ni cero."),
      need(input$age <= 100, "La edad está fuera del rango permitido (1–100).")
    )
    
    data.frame(
      Age = (input$age - escala$media) / escala$sd,
      
      IDH1 = as.integer(input$IDH1),
      ATRX = as.integer(input$ATRX),
      TP53 = as.integer(input$TP53),
      CIC  = as.integer(input$CIC),
      PTEN = as.integer(input$PTEN),
      EGFR = as.integer(input$EGFR),
      IDH2 = as.integer(input$IDH2),
      
      Gender = factor("Male", levels = c("Male", "Female")),
      Race = factor(
        "white",
        levels = c(
          "white",
          "black or african american",
          "american indian or alaska native",
          "asian"
        )
      ),
      MUC16 = 0,
      PIK3CA = 0,
      NF1 = 0,
      PIK3R1 = 0,
      FUBP1 = 0,
      RB1 = 0,
      NOTCH1 = 0,
      BCOR = 0,
      CSMD3 = 0,
      SMARCA4 = 0,
      GRIN2A = 0,
      FAT4 = 0,
      PDGFRA = 0
    )
  })
  
  output$resultado <- renderText({
    pred <- predict(modelo, new_data = datos_paciente(), type = "class")
    paste("Predicción:", as.character(pred$.pred_class))
  })
  
  output$probabilidad <- renderText({
    prob <- predict(modelo, new_data = datos_paciente(), type = "prob")
    round(prob$.pred_GBM, 3)
  })
}

shinyApp(ui, server)