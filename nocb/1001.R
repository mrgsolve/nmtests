#' ---
#' title: Time-varying F and parameter
#' output: github_document
#' ---

#' # Intro
#' 
#' This vignette added to support this issue on github
#' https://github.com/metrumresearchgroup/mrgsolve/issues/1395
#' 
#' In the model, we have bioavailabilty set according to a model parameter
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

