# --- Packages (quiet install & load) ---
pkgs <- c("shiny")
need <- setdiff(pkgs, rownames(installed.packages()))
if (length(need)) suppressMessages(install.packages(need, repos = "https://cloud.r-project.org", quiet = TRUE))
invisible(lapply(pkgs, function(p) suppressPackageStartupMessages(
  library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)
)))

# ===== Model helpers =====
u  <- function(c, sigma) if (abs(sigma-1) < 1e-8) log(c) else c^(1-sigma)/(1-sigma)
uc <- function(c, sigma) c^(-sigma)

mps_crra <- function(beta, sigma, r){
  theta <- beta^(1/sigma) * (1+r)^(1/sigma - 1)
  theta / (1 + theta)
}
mpc_crra <- function(beta, sigma, r) 1 - mps_crra(beta, sigma, r)

solve_optimum <- function(W, beta, sigma, r){
  k <- (beta*(1+r))^(1/sigma)               # c'/c
  c  <- W / (1 + k/(1+r))
  cp <- k * c
  list(c=c, cp=cp, U=u(c, sigma) + beta*u(cp, sigma))
}

# Simple HtM wrapper (consume income each period; no borrowing/saving)
opt_by_type <- function(type, y, yp, r, beta, sigma){
  W <- y + yp/(1+r)
  base <- solve_optimum(W, beta, sigma, r)
  if(type == "Ricardian") {
    MPC <- 1 - mps_crra(beta, sigma, r)
    return(list(c=base$c, cp=base$cp, MPC=MPC))
  } else { # Hand-to-Mouth
    c  <- y
    cp <- (1+r)*(W - c)  # equals yp algebraically
    return(list(c=c, cp=cp, MPC=1))
  }
}

# Apply tax timing to incomes (inputs in $1,000s; tauK is thousands of $)
apply_tax <- function(y, yp, r, tauK, pattern){
  if (pattern == "today")    return(list(y = y + tauK, yp = yp))
  if (pattern == "tomorrow") return(list(y = y,         yp = yp + tauK))
  if (pattern == "deficit")  return(list(y = y + tauK,  yp = yp - (1+r)*tauK))
  stop("Unknown pattern")
}

# Per-dollar (dimensionless) multipliers by type & timing
mu_ric <- function(MPS, r, pattern){
  if (pattern == "today")    return(1 + r*MPS)
  if (pattern == "tomorrow") return((1 + r*MPS)/(1+r))
  if (pattern == "deficit")  return(0)
}
mu_htm <- function(r, pattern){
  if (pattern == "today")    return(1)
  if (pattern == "tomorrow") return(1)
  if (pattern == "deficit")  return(-r)
}

# Fixed tax-cut size (dollars). Change if desired.
TAU_DOLLARS <- 100

# ===== UI =====
ui <- fluidPage(
  titlePanel("From MRS to MPC/MPS (units: $1,000)"),
  sidebarLayout(
    sidebarPanel(
      sliderInput("beta","β (patience)", min=0.90, max=1.00, value=0.96, step=0.005),
      sliderInput("sigma","σ (CRRA, EIS = 1/σ)", min=0.3, max=3.0, value=1.0, step=0.1),
      sliderInput("r","real rate r", min=0, max=0.08, value=0.03, step=0.005),
      numericInput("y","current income y (in $1,000s)", value=1.0, min=0.1, step=0.1),
      numericInput("yp","future income y' (in $1,000s)", value=1.0, min=0.0, step=0.1),
      selectInput("typeA","Type A", choices=c("Ricardian","HtM"), selected="Ricardian"),
      selectInput("typeB","Type B", choices=c("Ricardian","HtM"), selected="HtM"),
      sliderInput("wB","Share of Type B", min=0, max=1, value=0.3, step=0.05),
      selectInput("taxPattern", "Tax cut timing",
                  choices = list(
                    "1) Tax cut today, none tomorrow" = "today",
                    "2) None today, tax cut tomorrow" = "tomorrow",
                    "3) Deficit-funded: cut today, + (1+r)×τ tomorrow" = "deficit"
                  ),
                  selected = "today"
      ),
      helpText("All flows are in thousands of dollars. Perfect information; lump-sum taxes.")
    ),
    mainPanel(
      plotOutput("ccplot", height="420px"),
      verbatimTextOutput("numbers"),
      verbatimTextOutput("taxbox"),
      tags$hr(),
      h4("Aggregate (mixture of A and B)"),
      verbatimTextOutput("agg")
    )
  )
)

# ===== Server =====
server <- function(input, output, session){
  
  output$ccplot <- renderPlot({
    beta <- input$beta; sigma <- input$sigma; r <- input$r
    y <- input$y; yp <- input$yp
    W <- y + yp/(1+r)
    sol <- solve_optimum(W, beta, sigma, r)
    
    # Budget line: c' = (1+r)(W - c)
    cgrid <- seq(1e-3, max(2*sol$c, 2*y), length.out=200)
    bl    <- (1+r)*(W - cgrid)
    
    # Indifference curve through optimum
    Ustar <- u(sol$c, sigma) + beta*u(sol$cp, sigma)
    ic <- if (abs(sigma-1) < 1e-8) {
      exp((Ustar - log(cgrid))/beta)
    } else {
      pmax(((Ustar - u(cgrid, sigma))*(1 - sigma)/beta)^(1/(1 - sigma)), 0)
    }
    
    plot(cgrid, bl, type="l", lwd=2, xlab="c today (in $1,000s)", ylab="c' tomorrow (in $1,000s)")
    lines(cgrid, ic, lwd=2, lty=2)
    points(sol$c, sol$cp, pch=19, cex=1.2)
    legend("topright", bty="n",
           legend=c("Budget line","Indifference curve (through optimum)","Optimum"),
           lty=c(1,2,NA), pch=c(NA,NA,19), lwd=c(2,2,NA))
  })
  
  output$numbers <- renderText({
    beta <- input$beta; sigma <- input$sigma; r <- input$r
    y <- input$y; yp <- input$yp; W <- y + yp/(1+r)
    sol <- solve_optimum(W, beta, sigma, r)
    MPC <- 1 - mps_crra(beta, sigma, r); MPS <- 1 - MPC
    sprintf("Interior benchmark (Ricardian): c = %.3f, c' = %.3f  |  MPC_y = %.3f, MPS = %.3f  |  MRS at optimum = 1+r = %.3f",
            sol$c, sol$cp, MPC, MPS, 1+r)
  })
  
  # --- Tax-cut multiplier proxy box (by timing + heterogeneity) ---
  output$taxbox <- renderText({
    beta <- input$beta; sigma <- input$sigma; r <- input$r
    y <- input$y; yp <- input$yp
    typeA <- input$typeA; typeB <- input$typeB
    wB <- input$wB; wA <- 1 - wB
    pattern <- input$taxPattern
    
    # Type-level per-$ multipliers
    MPS_R <- mps_crra(beta, sigma, r)
    muA <- if (typeA == "Ricardian") mu_ric(MPS_R, r, pattern) else mu_htm(r, pattern)
    muB <- if (typeB == "Ricardian") mu_ric(MPS_R, r, pattern) else mu_htm(r, pattern)
    mu_agg <- wA*muA + wB*muB
    
    # Discrete aggregate Δ(c+c') for a $100 cut
    tauK <- TAU_DOLLARS / 1000
    A0 <- opt_by_type(typeA, y, yp, r, beta, sigma)
    B0 <- opt_by_type(typeB, y, yp, r, beta, sigma)
    adj <- apply_tax(y, yp, r, tauK, pattern)
    A1 <- opt_by_type(typeA, adj$y, adj$yp, r, beta, sigma)
    B1 <- opt_by_type(typeB, adj$y, adj$yp, r, beta, sigma)
    dC_aggr_usd <- 1000 * ( wA*((A1$c+A1$cp) - (A0$c+A0$cp)) + wB*((B1$c+B1$cp) - (B0$c+B0$cp)) )
    
    label <- switch(pattern,
                    "today"   = "Tax cut today, none tomorrow",
                    "tomorrow"= "None today, tax cut tomorrow",
                    "deficit" = "Deficit-funded: cut today, +(1+r)×τ tomorrow")
    sprintf(paste0("Policy: %s.\n",
                   "Tax cut size: $%d.\n",
                   "Aggregate tax cut multiplier (∂(c+c')/∂τ): %.3f.\n",
                   "Change in c + c' (aggregate): $%.2f.\n",
                   "[Type A: %s, μ=%.3f | Type B: %s, μ=%.3f | w_B=%.2f]"),
            label, TAU_DOLLARS, mu_agg, dC_aggr_usd, typeA, muA, typeB, muB, wB)
  })
  
  output$agg <- renderText({
    pars <- list(beta=input$beta, sigma=input$sigma, r=input$r, y=input$y, yp=input$yp)
    A <- opt_by_type(input$typeA, pars$y, pars$yp, pars$r, pars$beta, pars$sigma)
    B <- opt_by_type(input$typeB, pars$y, pars$yp, pars$r, pars$beta, pars$sigma)
    wB <- input$wB; wA <- 1 - wB
    MPC_agg <- wA*A$MPC + wB*B$MPC
    sprintf("Type A: MPC=%.3f | Type B: MPC=%.3f | Aggregate MPC=%.3f  (for a small change in current income)",
            A$MPC, B$MPC, MPC_agg)
  })
}

shinyApp(ui, server)

#-------------------------------To Do-------------------------------------------
# 1. There's a lot going on here. WORK WITH YOUR WHOLE GROUP TOGETHER TO MAKE SURE
#    EVERYONE CAN ANSWER THE FOLLOWING:
#
#    a. What do each of the three sliders represent? What could we use to test the effects
#       of a monetary policy shock?
#    b. What do the Type A and Type B drop down menus represent?
#    c. What options are given in the Tax cut timing dropdown menu? Don't just repeat
#       what they say; answer this in your own words.
#    d. What is the plot/graph showing to the right?
#    e. What information does the first text box give you? For what agent types?
#    f. What information does the second text box give you?
#    g. What information does the last text box give you?
#
# 2. In order to match Gali's (1999) empirics about labor supply falling after a good
#    tech shock we needed sigma > 1.
#
#    a. What does that imply about a Ricardian/wealthy agent's MPS compared to
#       the sigma = 1 benchmark?
#    b. Could observing a particular tax multiplier value in the data tell us anything
#       about what we should set sigma to?
#       [Hint: change sigma and see what happens to the aggregate tax multiplier]
#
# 3. We could think of analyzing monetary policy by using Fisher's equation.
#
#    a. What is Fisher's equation? In that equation, what variable would the central bank
#       affect, and how would that change one of our sliders?
#    b. How does the Fed raising rates impact the tax multiplier under the Tax cut
#       today, none tomorrow timing?
#    c. What would this imply about government stimulus checks during COVID while the Fed
#       is raising interest rates?
#    d. How does your answer change if we switch the tax timing to Deficit-funded, so
#       agents expect they will have to pay the tax back next period?
#    e. Which do you think is a more accurate description of COVID-era policy?
#    f. What does this tell you about the fiscal/monetary policy interaction? Try to
#       answer this question hypothetically envisioning Congress and the Fed.
#
# 4. Heterogeneity (different types of agents) heavily affects our models.
#
#    a. What happens to aggregate MPS = 1 - MPC when we have more hand-to-mouth agents?
#    b. Set the share of HtM = 30%. Suppose there is a tax cut of $100 today with nothing
#       expected tomorrow, but the Fed raises interest rates from 3% to 4% to combat inflation.
#       How does the gain in consumption from the tax break change when the Fed raises rates?
#    c. Redo (b) but with HtM share set to 50%. How does your answer change?
#    d. What does this suggest about the sensitivity of fiscal/monetary policy interaction
#       to the cross-sectional composition of wealth?
#
# 5. Can you find a combination of options which delivers a purely Ricardian tax break?
#    How do you know it's purely Ricardian? Does this environment seem realistic to you?
#
# 6. THIS QUESTION SHOULD BE DONE AS A FULL GROUP.
#    Read the summary table of empirical estimates of tax multipliers. Each study varies
#    massively in terms of technique used, time horizon used, etc. And each study
#    finds a wide variety of tax multiplier estimates. Given your work today, offer
#    at least five reasons why we might be unsurprised to find so many wildly different
#    estimates in the data. If I forced you to pick a multiplier you think is the "truth",
#    what would you pick?