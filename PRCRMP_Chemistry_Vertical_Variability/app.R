library(shiny)
library(plotly)
library(tidyverse)
library(scales)

ui <- fluidPage(
  titlePanel("Puerto Rico Coral Reef Monitoring Program Water Quality Data 2023-2025"),
  
  sidebarLayout(
    sidebarPanel(
      # Data selection controls
      selectInput("region", "Choose Region:",
                  choices = c("All Regions" = "All Regions",
                              "North/Northeast" = "North/Northeast",
                              "West" = "West",
                              "South" = "South",
                              "Vieques/Culebra" = "Vieques/Culebra"),
                  selected = "All Regions"),
      
      # Dynamic variable selection
      uiOutput("x_variable"),
      uiOutput("y_variable"),
      uiOutput("color_variable"),
      h5("Data are from Courtney et al. (2026) Puerto Rico Coral Reef Monitoring Program Water Quality Data from 2023–2025. Sci Data 13, 150", tags$a(href="https://doi.org/10.1038/s41597-025-06468-6", 
                                                                                                                                                      "https://doi.org/10.1038/s41597-025-06468-6"))),
    
    mainPanel(
      # Interactive plot output
      plotlyOutput("interactive_plot", height = "500px"),
      
      # Plot interaction feedback
      fluidRow(
        column(6,
               h4("Click Information"),
               verbatimTextOutput("click_info")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  
  PRCRMP_data <- read_csv("differences.csv")
  
  # Reactive dataset selection
  selected_data <- reactive({
    switch(input$region,
           "All Regions" = PRCRMP_data,
           "North/Northeast" = filter(PRCRMP_data,Region=="North/Northeast"),
           "West" = filter(PRCRMP_data,Region=="West"),
           "Southwest" = filter(PRCRMP_data,Region=="Southwest"),
           "South" = filter(PRCRMP_data,Region=="South"),
           "Southeast" = filter(PRCRMP_data,Region=="Southeast"),
           "Vieques/Culebra" = filter(PRCRMP_data,Region=="Vieques/Culebra"),
           "Mona/Desecheo"=filter(PRCRMP_data,Region=="Mona/Desecheo"))
  })
  
  # Dynamic variable selection UI
  
  output$x_variable <- renderUI({
    data <- selected_data()
    #numeric_vars <- names(data)[sapply(data, is.numeric)]
    numeric_vars <- names(data)
    
    selectInput("x_var", "X Variable:",
                choices = numeric_vars,
                selected = numeric_vars[1])
  })
  
  output$y_variable <- renderUI({
    data <- selected_data()
    numeric_vars <- names(data)[sapply(data, is.numeric)][6:12]
        
    selectInput("y_var", "Y Variable:",
                choices = numeric_vars,
                selected = numeric_vars[min(1, length(numeric_vars))])
  })
  
  output$color_variable <- renderUI({
    data <- selected_data()
    factor_vars <- names(data)[sapply(data, function(x) is.factor(x) || is.character(x))]
    
    if(length(factor_vars) > 0) {
      selectInput("color_var", "Color Variable:",
                  choices = c("None" = "", factor_vars),
                  selected = factor_vars[1])
    }
  })
  
  # Create interactive plot
  output$interactive_plot <- renderPlotly({
    req(input$x_var,input$y_var)
    
    data <- selected_data()
    data$Date=as.Date(data$Date, "%m/%d/%Y")
    
    # Base ggplot
    p <- ggplot(data=data, aes_string(x = input$x_var, y = input$y_var)) + 
      geom_point(aes_string(color = input$color_var), size = 3) + geom_line(aes_string(color = input$color_var), size = 1)+
      theme_classic()
    
    
    # Add labels
    p <- p + labs(
      title = paste(input$x_var, "vs", input$y_var),
      x = input$x_var,
      y = input$y_var
    )
    
    # Convert to plotly
    ggplotly(p, tooltip = c("x", "y", "colour")) %>%
      layout(
        hovermode = "closest",
        showlegend = TRUE
      ) %>%
      config(
        displayModeBar = TRUE,
        modeBarButtonsToRemove = c("pan2d", "select2d", "lasso2d", "autoScale2d"),
        displaylogo = FALSE
      )
  })
  
  
  # Handle click events
  output$click_info <- renderPrint({
    click_data <- event_data("plotly_click")
    
    if(is.null(click_data)) {
      cat("Click on points to see details")
    } else {
      data <- selected_data()
      point_index <- click_data$pointNumber + 1
      
      cat("Clicked Point:\n")
      cat("Row:", point_index, "\n")
      
      # Show all variables for clicked point
      if(point_index <= nrow(data)) {
        clicked_row <- data[point_index, ]
        for(col in names(clicked_row)) {
          cat(paste0(col, ": ", clicked_row[[col]]), "\n")
        }
      }
    }
  })
}

shinyApp(ui = ui, server = server)