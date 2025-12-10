library(shiny)
library(extraDistr)
library(stats)
library(shinybusy)  # Add this library

# Define UI
ui <- fluidPage(
  # Add the busy indicator
  add_busy_spinner(spin = "fading-circle", color = "#112446", position = "full-page"),
  
  titlePanel("G-P of Scale Mixture Normal Distributions in Matched Case"),
  sidebarLayout(
    sidebarPanel(
      h4("Shared Parameters"),
      numericInput("xi1", "Mean (\u03be1):", 0),
      numericInput("xi2", "Mean (\u03be2):", 0),
      numericInput("rho", "Correlation (\u03c1):", 0.5),
      numericInput("nv", "Shape (\u03C5):", 3),
      numericInput("a", "Parameter a:", -1),
      numericInput("b", "Parameter b:", 0),
      
      h4("Extra Parameter for Pearson Type VII"),
      numericInput("delta", "Delta (\u03b4):", 5),
      
      h4("Plot Settings"),
      sliderInput("wrange", "Range of W:", min = -100, max = 100, value = c(-10, 10)),
      
      # Add an Update Button
      actionButton("update", "Update")
    ),
    mainPanel(
      plotOutput("densityPlot"),
      verbatimTextOutput("probOutput")
    )
  )
)

# Define Server
server <- function(input, output) {
  
  # Density Functions
  f1_w <- function(w, xi1, xi2, rho, nv, a, b) {
    nt <- function(w, xi1, xi2, rho, nv, a, b, u) {
      dnorm(w, xi1 + a * xi2 + b, sqrt((1 + 2 * a * rho + a^2) / u)) * dbeta(u, nv, 1)
    }
    val <- integrate(Vectorize(nt), lower = 0, upper = 1, w = w, xi1 = xi1, xi2 = xi2, rho = rho, nv = nv, a = a, b = b)
    return(val$value)
  }
  
  igf <- function(x, a, b) {
    b^a * x^(-(a + 1)) * exp(-b / x) / gamma(a)
  }
  
  f2_w <- function(w, xi1, xi2, rho, nv, a, b) {
    nt <- function(w, xi1, xi2, rho, nv, a, b, u) {
      dnorm(w, xi1 + a * xi2 + b, sqrt((1 + 2 * a * rho + a^2) / u)) * igf(u, nv / 2, nv / 2)
    }
    val <- integrate(Vectorize(nt), lower = 0, upper = Inf, w = w, xi1 = xi1, xi2 = xi2, rho = rho, nv = nv, a = a, b = b)
    return(val$value)
  }
  
  f3_w <- function(w, xi1, xi2, rho, nv, delta, a, b) {
    inte <- function(w, xi1, xi2, rho, nv, delta, a, b, u) {
      dnorm(w, xi1 + a * xi2 + b, sqrt((1 + 2 * a * rho + a^2) / u)) * dgamma(u, shape = nv / 2, rate = delta / 2)
    }
    val1 <- integrate(Vectorize(inte), lower = 0, upper = Inf, w = w, xi1 = xi1, xi2 = xi2, rho = rho, nv = nv, delta = delta, a = a, b = b)
    return(val1$value)
  }
  
  # Observe Event for Update Button
  observeEvent(input$update, {
    # Render Density Plot
    output$densityPlot <- renderPlot({
      w_vals <- seq(isolate(input$wrange[1]), isolate(input$wrange[2]), length.out = 100)
      
      f1_vals <- Vectorize(f1_w)(w_vals, isolate(input$xi1), isolate(input$xi2), isolate(input$rho), 
                                 isolate(input$nv), isolate(input$a), isolate(input$b))
      f2_vals <- Vectorize(f2_w)(w_vals, isolate(input$xi1), isolate(input$xi2), isolate(input$rho), 
                                 isolate(input$nv), isolate(input$a), isolate(input$b))
      f3_vals <- Vectorize(f3_w)(w_vals, isolate(input$xi1), isolate(input$xi2), isolate(input$rho), 
                                 isolate(input$nv), isolate(input$delta), isolate(input$a), isolate(input$b))
      
      plot(w_vals, f1_vals, type = "l", col = "blue", lwd = 2, ylim = c(0, max(c(f1_vals, f2_vals, f3_vals))), 
           ylab = "Density", xlab = "W", main = "Density Functions of W")
      lines(w_vals, f2_vals, col = "red", lwd = 2)
      lines(w_vals, f3_vals, col = "black", lwd = 2)
      legend("topright", legend = c("Z for Slash", "Z for symmetric Variance Gamma", "Z for Pearson Type VII"), col = c("blue", "red", "black"), lwd = 2)
    })
    
    # Render Probability Output
    output$probOutput <- renderText({
      p1 <- tryCatch(
        integrate(Vectorize(f1_w), lower = 0, upper = Inf, isolate(input$xi1), isolate(input$xi2), 
                  isolate(input$rho), isolate(input$nv), isolate(input$a), isolate(input$b))$value,
        error = function(e) NA
      )
      p2 <- tryCatch(
        integrate(Vectorize(f2_w), lower = 0, upper = Inf, isolate(input$xi1), isolate(input$xi2), 
                  isolate(input$rho), isolate(input$nv), isolate(input$a), isolate(input$b))$value,
        error = function(e) NA
      )
      p3 <- tryCatch(
        integrate(Vectorize(f3_w), lower = 0, upper = Inf, isolate(input$xi1), isolate(input$xi2), 
                  isolate(input$rho), isolate(input$nv), isolate(input$delta), isolate(input$a), isolate(input$b))$value,
        error = function(e) NA
      )
      
      paste(
        "P(W > 0):",
        "\n Slash:", ifelse(is.na(p1), "Calculation failed", round(p1, 4)),
        "\n symmetric Variance Gamma:", ifelse(is.na(p2), "Calculation failed", round(p2, 4)),
        "\n Pearson Type VII:", ifelse(is.na(p3), "Calculation failed", round(p3, 4))
      )
    })
  })
}

# Run the application 
shinyApp(ui = ui, server = server)