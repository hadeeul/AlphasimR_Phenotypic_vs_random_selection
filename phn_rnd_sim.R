rm(list = ls())
library(AlphaSimR)
library(ggplot2)
set.seed(123)
#-------------------------
# Basic parameters,references are mentioned in the parameters.md section
#---------------------------
nMale = 20
nFemale = 200
noOffspring = 4

mu = 26.47
sex_diff = 5.47
sd_p = 11.63
Vp = sd_p^2

h2 = 0.30
c2 = 0.10

Va = Vp * h2
Vc = Vp * c2
Ve = Vp - Va - Vc
#---------------------------------
# Historical population
#-----------------------------------------
Historicalpop = runMacs2(
  nInd = 500, nChr = 10, segSites = 1000,
  histNe = 1000, histGen = 1000
)

SP = SimParam$new(Historicalpop)
SP$addTraitA(nQtlPerChr = 100, mean = 0, var = Va)
SP$setSexes("yes_sys")

#-------------------------------------------
#function to make next gen by random mating
#---------------------------------------------
makenextgen = function(pop) {
  males = which(isMale(pop))
  females = which(isFemale(pop))
  
  slcmaleidx = sample(males, nMale, replace = FALSE)
  slcfemaleidx = sample(females, nFemale, replace = FALSE)
  
  slcmale = pop[slcmaleidx]
  slcfemale = pop[slcfemaleidx]
  
  crsplan = cbind(1:nFemale, rep(1:nMale, each = 10))
  
  offspring = makeCross2(
    females = slcfemale, males = slcmale, crossPlan = crsplan,
    nProgeny = noOffspring, simParam = SP
  )
  return(offspring)
}

#-----------------------------------------------
#function to make phenotype with CEE(common environmental effect)
#--------------------------------------------------------------
makepheno = function(pop, mu = 26.47, sex_diff = 5.47) {
  n = pop@nInd
  A = gv(pop)[, 1]
  damid = pop@mother
  dams = unique(damid)
  
  c_dam = rnorm(length(dams), mean = 0, sd = sqrt(Vc))
  C = c_dam[match(damid, dams)]
  E = rnorm(n, mean = 0, sd = sqrt(Ve))
  
  sex_eff = ifelse(isMale(pop), sex_diff, 0)
  
  ADG = mu + sex_eff + A + C + E
  
  pop@pheno = matrix(data = ADG, ncol = 1)
  colnames(pop@pheno) = "ADG"
  
  return(pop)
}

#---------------------------------------------
#function for phenotypic selection and creat next gen
#-----------------------------------------------
makephenogen = function(pop) {
  males = which(isMale(pop))
  females = which(isFemale(pop))
  
  ADG = pop@pheno[, 1]
  
  maleorder = order(ADG[males], decreasing = TRUE)
  slcmaleidx = males[maleorder[1:nMale]]
  
  femaleorder = order(ADG[females], decreasing = TRUE)
  slcfemaleidx = females[femaleorder[1:nFemale]]
  
  slcmale = pop[slcmaleidx]
  slcfemale = pop[slcfemaleidx]
  
  crsplan = cbind(1:nFemale, rep(1:nMale, each = 10))
  
  nextpop = makeCross2(
    females = slcfemale, males = slcmale, crossPlan = crsplan,
    nProgeny = noOffspring, simParam = SP
  )
  return(nextpop)
}
#--------------------------------------------------------------------------
# Simulation for both scenarios (shared Gen 0-3, split at Gen 4-10)
#-----------------------------------------------------------------------------
Run_sim = function() {
  rnd_pheno = numeric(11)
  phn_pheno = numeric(11)
  
  curr_pop = newPop(Historicalpop, simParam = SP)
  curr_pop = makepheno(curr_pop, mu = mu, sex_diff = sex_diff)
  rnd_pheno[1] = phn_pheno[1] = mean(curr_pop@pheno[, 1])
  #---------------------------------------
  # Gen 1 to Gen 3 (Random mating)
  #-------------------------------------------------
  for (g in 1:3) {
    curr_pop = makenextgen(curr_pop)
    curr_pop = makepheno(curr_pop, mu = mu, sex_diff = sex_diff)
    rnd_pheno[g + 1] = phn_pheno[g + 1] = mean(curr_pop@pheno[, 1])
  }
  
  pop_rnd = curr_pop
  pop_phn = curr_pop
  #-------------------------------------------------------------------------
  # Gen 4 to Gen 10 (Scenario 1: Random vs Scenario 2: Phenotypic)
  #------------------------------------------------------------------------
  for (g in 4:10) {
    pop_rnd = makenextgen(pop_rnd)
    pop_rnd = makepheno(pop_rnd, mu = mu, sex_diff = sex_diff)
    rnd_pheno[g + 1] = mean(pop_rnd@pheno[, 1])
    
    pop_phn = makephenogen(pop_phn)
    pop_phn = makepheno(pop_phn, mu = mu, sex_diff = sex_diff)
    phn_pheno[g + 1] = mean(pop_phn@pheno[, 1])
  }
  
  return(list(random = rnd_pheno, phenotypic = phn_pheno))
}
#-----------------------
# Run 20 simulations
#----------------------------------
nRuns = 20
rnd_results = matrix(NA, nrow = nRuns, ncol = 11)
phn_results = matrix(NA, nrow = nRuns, ncol = 11)

for (r in 1:nRuns) {
  res = Run_sim()
  rnd_results[r, ] = res$random
  phn_results[r, ] = res$phenotypic
}
#------------------------
# Comparison table
#---------------------------------
summary_df = data.frame(
  Generation = 0:10,
  Random_ADG = round(colMeans(rnd_results), 3),
  Phenotypic_ADG = round(colMeans(phn_results), 3)
)

print(summary_df, row.names = FALSE)
#-------
# Plot
#------------
plot_df = data.frame(
  Generation = rep(0:10, 2),
  Avg_ADG = c(summary_df$Random_ADG, summary_df$Phenotypic_ADG),
  Scenario = rep(c("Random Selection", "Phenotypic Selection"), each = 11)
)

out_dir = "B:/my project/random_vs_phenotypic"
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

p = ggplot(plot_df, aes(x = Generation, y = Avg_ADG, color = Scenario)) +
  geom_vline(xintercept = 3, linetype = "dashed", color = "grey40") +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  scale_x_continuous(breaks = 0:10) +
  labs(
    title = "Random vs. Phenotypic Selection (Average ADG)",
    x = "Generation",
    y = "Average Phenotype (ADG)"
  ) +
  theme_minimal()

print(p)
#---------------------
# Save CSV & plot
#--------------------------
write.csv(summary_df, file = file.path(out_dir, "comparison_avg_phenotype.csv"), row.names = FALSE)
ggsave(file.path(out_dir, "comparison_avg_phenotype.png"), plot = p, width = 8, height = 5, dpi = 300)
