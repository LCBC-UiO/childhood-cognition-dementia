# WP1: Audit of original mortality classification
# Run after the original script, with model_army_all and cdr loaded.
# Read-only audit: no changes to original data or models.

library(dplyr)
stopifnot(exists("model_army_all"), exists("cdr"))
stopifnot(!anyDuplicated(cdr$ID), !anyDuplicated(model_army_all$ID))

wp1 <- model_army_all %>%
  filter(death == 1) %>%
  select(ID, cohort, cause_group, cause_group2) %>%
  left_join(cdr %>% select(ID, AR, ULORSAK), by = "ID") %>%
  mutate(
    u = toupper(trimws(as.character(ULORSAK))),
    f = substr(u, 1, 1),
    n3 = suppressWarnings(as.integer(substr(u, 1, 3))),
    e3 = suppressWarnings(as.integer(substr(u, 2, 4))),
    n2 = suppressWarnings(as.integer(substr(u, 2, 3))),
    year = suppressWarnings(as.integer(as.character(AR))),
    # Provisional Swedish ICD transition years; verify before recoding.
    icd = case_when(
      is.na(year) ~ "Unknown",
      year < 1969 ~ "ICD7",
      year < 1987 ~ "ICD8",
      year < 1997 ~ "ICD9",
      TRUE ~ "ICD10"
    )
  )

cat("\n1. Sample and death counts (expected 9412 / 2247)\n")
print(c(N = nrow(model_army_all), deaths = nrow(wp1)))
print(table(wp1$cause_group, useNA = "ifany"))
print(table(wp1$cause_group2, useNA = "ifany"))

cat("\n2. Broad causes by ICD revision\n")
print(with(wp1, table(icd, cause_group, useNA = "ifany")))

cat("\n3. External subgroups by ICD revision\n")
print(with(subset(wp1, cause_group == "External"),
           table(icd, cause_group2, useNA = "ifany")))

cat("\n4. Historical neoplasm codes 140-299\n")
wp1 %>% filter(between(n3, 140, 299)) %>%
  count(icd, n3, cause_group) %>% print(n = Inf)

cat("\n5. Historical external codes (three-digit blocks)\n")
wp1 %>% filter(icd != "ICD10", cause_group == "External") %>%
  mutate(block = if_else(f == "E", paste0("E", e3), as.character(n3))) %>%
  count(icd, block, cause_group2) %>% print(n = Inf)

cat("\n6. ICD10 Y codes, including medical complications\n")
wp1 %>% filter(icd == "ICD10", f == "Y") %>%
  count(n2, cause_group2) %>% print(n = Inf)

cat("\n7. Potential historical CVD/respiratory overlap\n")
wp1 %>% filter(between(n3, 330, 334) | between(n3, 460, 468) |
                 between(n3, 520, 527)) %>%
  count(icd, n3, cause_group) %>% print(n = Inf)

cat("\n8. Missing cause or registry year\n")
print(c(missing_cause = sum(is.na(wp1$u) | wp1$u == ""),
        missing_year = sum(is.na(wp1$year))))
cat("\nWP1 audit complete. No original objects modified.\n")
