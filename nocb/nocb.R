#' ---
#' title: Time-varying F, R, D, and ALAG based on data set covariate
#' output: github_document
#' ---

#' # Intro
#' 
#' This vignette added to support this issue on github
#' https://github.com/metrumresearchgroup/mrgsolve/issues/1395
#' 
#' In the model, we have bioavailabilty set according to a model parameter. 
#' 
#' The test is expanded to cover D, R, and ALAG
#' 
#' 

#+ message = FALSE
library(mrgsolve)
library(dplyr)
library(tidyr)
library(bbr)
library(here)
library(data.table)
library(ggplot2)
library(mrgsolve)
theme_set(theme_bw())

doses <- tibble(
  C = NA_real_,
  ID   = 1,
  TIME = c(0, 24, 48, 72),
  EVID = 1,
  AMT  = c(1000, 1000, 1000, 1000),
  CMT  = 1,
  II = 0,
  ADDL = 0,
  RATE = 0,
  DOSE = c(1000, 100, 100, 1000), 
  FCL = 1
)

times <- data.frame(
  ID = 1,
  TIME = seq(0,168,0.1), 
  EVID = 0, 
  RATE = 0, ADDL = 0,
  CMT = 2, AMT = 0, FCL = 1
)

data <- bind_rows(doses, times) %>% arrange(TIME, EVID)
data <- mutate(data, DV = NA_real_)
data <- mutate(data, FCL = ifelse(TIME >= 90 & TIME <= 100, 0.01, 1))
data <- mutate(data, NUM = row_number(), .after = 1)


data1 <- fill(data, DOSE, .direction = "updown") 
fwrite(data1, file = "data/1001.csv", na = '.', quote = FALSE)

#+ message = FALSE
mod <- mread("1001.txt")
outt <- mrgsim(mod, data1)


bb <- read_model(here("nocb/1001"))
submit_model(bb, .mode = "local", .overwrite = TRUE)

#+ message = FALSE
out <- nm_join(bb)


head(out)
filter(data1, EVID==1)

#' # How does NONMEM and mrgsolve handle time-varying F

#' The NONMEM bioavailability pattern is reduced, full, full, reduced
ggplot(out, aes(TIME, GUT)) + geom_line()

#' We get the same result with mrgsolve
ggplot(as.data.frame(outt), aes(TIME, A1)) + geom_line()

#' # Overlay concentration time profile

#' Time varying clearance is also captured as nocb
ggplot(out, aes(TIME, CP)) + 
  geom_vline(xintercept = c(90, 100), lty = 2) + 
  geom_line(lwd = 3, color = "lightgrey") + 
  geom_line(data = as.data.frame(outt), aes(TIME, CP), lwd = 0.5, color = "red3") + 
  labs(subtitle = "Grey: NONMEM, Red: mrgsolve")


#' # Time-varying D1, R1 and ALAG1
#' 
#' We repeat the exercise for duration (`D1`), rate (`R1`) and lag time
#' (`ALAG1`).  In each model, the parameter is set from a data set column
#' `PAR`, which changes value at the dose records (reduced, full, full, 
#' reduced pattern like `DOSE` above). `D1` uses `RATE = -2` and `R1` uses 
#' `RATE = -1` on the dose records.
#' 
#' Note: NONMEM re-evaluates `R1` at every record while an infusion is 
#' running, so `PAR` must be carried forward from the preceding dose (LOCF). 
#' Filling it backward from the next dose changes the rate mid-infusion 
#' in NONMEM and produces a spurious mismatch for `R1`.
#' 

make_data <- function(par, rate = 0) {
  d <- bind_rows(
    tibble(
      C = NA_real_, ID = 1, TIME = c(0, 24, 48, 72), EVID = 1, 
      AMT = 1000, CMT = 1, II = 0, ADDL = 0, RATE = rate, 
      PAR = par
    ),
    tibble(
      C = NA_real_, ID = 1, TIME = seq(0, 168, 0.1), EVID = 0, 
      AMT = 0, CMT = 2, II = 0, ADDL = 0, RATE = 0
    )
  )
  d <- arrange(d, TIME, EVID)
  # carry PAR forward (LOCF) from the preceding dose; see note above
  d <- fill(d, PAR, .direction = "downup")
  d <- mutate(d, DV = NA_real_)
  d <- mutate(d, NUM = row_number(), .after = 1)
  select(d, C, NUM, ID, TIME, EVID, AMT, CMT, II, ADDL, RATE, PAR, DV)
}

scenarios <- list(
  "1002" = list(label = "D1",    data = make_data(c(2, 10, 10, 2),   rate = -2)),
  "1003" = list(label = "R1",    data = make_data(c(500, 100, 100, 500), rate = -1)),
  "1004" = list(label = "ALAG1", data = make_data(c(0.5, 4, 4, 0.5)))
)

run_scenario <- function(run, x) {
  fwrite(x$data, file = paste0("data/", run, ".csv"), na = '.', quote = FALSE)
  mod <- mread(paste0(run, ".txt"))
  sim <- as.data.frame(mrgsim(mod, x$data))
  b <- read_model(here(file.path("nocb", run)))
  submit_model(b, .mode = "local", .overwrite = TRUE)
  nm <- nm_join(b)
  list(sim = sim, nm = nm)
}

#+ message = FALSE
res <- Map(run_scenario, names(scenarios), scenarios)

compare_plot <- function(run) {
  r <- res[[run]]
  lab <- scenarios[[run]]$label
  ggplot(r$nm, aes(TIME, CP)) + 
    geom_line(lwd = 3, color = "lightgrey") + 
    geom_line(data = r$sim, aes(TIME, CP), lwd = 0.5, color = "red3") + 
    labs(title = paste0("Time-varying ", lab), 
         subtitle = "Grey: NONMEM, Red: mrgsolve")
}

#' ## Duration (D1)
compare_plot("1002")

#' ## Rate (R1)
compare_plot("1003")

#' ## Lag time (ALAG1)
compare_plot("1004")

#' ## Numerical comparison
#' 
#' Maximum absolute difference in `CP` between NONMEM and mrgsolve
vapply(res, function(r) max(abs(r$nm$CP - r$sim$CP)), numeric(1))
