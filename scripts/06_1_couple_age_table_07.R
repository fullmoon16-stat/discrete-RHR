# Table 7. Summary statistics of the rounded entry ages in the full data set.
ages <- read.csv("data/coupleage.csv", colClasses = "integer")
stopifnot(identical(names(ages), c("X", "Y")), nrow(ages) == 14889L, !anyNA(ages))

summarize_age <- function(x) {
  quartiles <- quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
  c(minimum = min(x), first_quartile = quartiles[1], median = quartiles[2],
    mean = mean(x), variance = var(x), third_quartile = quartiles[3], maximum = max(x))
}

age_summary <- data.frame(variable = c("Male (X1)", "Female (X2)"),
                          t(vapply(ages, summarize_age, numeric(7))), row.names = NULL)
dir.create("results/reproduced", recursive = TRUE, showWarnings = FALSE)
write.csv(age_summary, "results/reproduced/table_07_couple_age.csv", row.names = FALSE)
print(age_summary, row.names = FALSE)
