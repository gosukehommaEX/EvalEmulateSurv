# Data shared by the test files.

# Dummy IPD, split by endpoint and group
ipd      <- gen_dummy_data(seed = 42)
ipd_os   <- ipd[ipd$TYPE == "OS", ]
grp1_os  <- ipd_os[ipd_os$GROUP == "1", ]
grp2_os  <- ipd_os[ipd_os$GROUP == "2", ]
tau_os   <- 36

# Small fixed data with tied event and censoring times. The expected values of
# the metrics in the test files were computed outside R in exact rational
# arithmetic, with the KM curve obtained by Efron's redistribute-to-the-right
# algorithm and the integral accumulated on a lattice of width 1/2.
small1 <- data.frame(
  TIME  = c(2, 3, 3, 5, 6, 8, 8, 9, 11, 12, 15, 18),
  EVENT = c(1, 1, 0, 1, 1, 0, 1, 1, 1, 0, 1, 0),
  SEX   = rep(c("M", "F"), 6)
)
small2 <- data.frame(
  TIME  = c(1, 3, 4, 5, 7, 8, 9, 9, 12, 13, 14, 20),
  EVENT = c(1, 1, 1, 0, 1, 1, 1, 0, 1, 1, 0, 1),
  SEX   = rep(c("M", "M", "F", "F"), 3)
)

# Remove one stratum from group 2 / set the subgroup of some rows to NA
grp2_no_us  <- grp2_os[grp2_os$REGION != "US", ]
grp1_sex_na <- grp1_os
grp1_sex_na$SEX[1:10] <- NA
