
    library(dplyr)
    library(tidyr)
    library(ggplot2)
    library(broom)
    library(purrr)
    library(tibble)
    library(tidyverse)
     
       vec_list <- list(
         c05 = c(2.531586018, 3.420228643, 4.256598171, 2.627768514),
         c11 = c(90.57202448, 73.42644914, 81.17123098, 61.05027104),
         c12 = c(4.856693309, 3.629321025, 3.202772565, 5.511152465),
         c18 = c(3.947141446, 3.604229939, 2.901679535, 2.985316487),
         c25 = c(74.95073261, 83.69706696, 81.12313973, 54.14394965),
         c28 = c(71.60107264, 73.31353925, 79.66994767),
         c31 = c(70.67688431, 38.68574983, 38.3846568, 30.98905924),
         c32 = c(57.40579081, 62.02045969, 77.56229646, 55.02841043),
         c34 = c(3.574957005, 4.053778561, 7.848805298, 4.775147279),
         c38 = c(67.38577022, 70.21479015, 47.96108791, 31.50551743),
         c40 = c(37.62774238,  49.36200687,  43.75205825, 47.35262908),
         c53 = c(2.684223457, 2.843133668, 3.066862517, 2.318311788),
         c66 = c(31.36124368,  38.55820348, 32.53634287, 46.68562438), 
         c67 = c(2.391494122,  4.762601737, 2.968589097, 4.149961057),
         c69 = c(20.31907498, 17.97096752, 19.53706947, 17.26214435),   
         c70 = c(68.14477557,  80.63177263,  64.06747411,  59.48626002), 
         c74 = c(3.591684396, 3.453683424, 3.313591528, 1.824853766),
         c79 = c(2.130128644,  2.345493798, 6.897434959, 2.93722524),
         c80 = c(34.68999441, 43.11641741,  49.77391886, 52.53393831),
         ctrl = c(100, 76.36210619, 61.29909097)
         )
      
       # ---------------------------
       # 2. DataFrame
       # ---------------------------
       df <- do.call(rbind, lapply(names(vec_list), function(name){
         data.frame(Compound = as.character(name), Wert = vec_list[[name]])
       }))
       
       df$Compound <- factor(df$Compound, levels = c("ctrl", setdiff(names(vec_list), "ctrl")))
       
       ctrl_mean <- mean(vec_list$ctrl)
       
       # ---------------------------
       # t-Test
       # ---------------------------
       compounds <- setdiff(names(vec_list), "ctrl")
       
       stats <- data.frame(Compound = compounds,
                           p_value = sapply(compounds, function(comp){
                             t.test(vec_list[[comp]], mu = ctrl_mean, alternative = "less")$p.value
                           }))
       
       stats$sig <- ifelse(stats$p_value < 0.001, "***",
                           ifelse(stats$p_value < 0.01, "**",
                                  ifelse(stats$p_value < 0.05, "*", NA)))
       
       stats <- stats %>% filter(!is.na(sig))
       
       # gleiche Reihenfolge
       stats$Compound <- factor(stats$Compound, levels = levels(df$Compound))
       
       # 🔥 Position für Sterne: max + Offset
       stats$y_pos <- sapply(stats$Compound, function(c){
         max(vec_list[[as.character(c)]]) + 5
       })
       
       # ---------------------------
       # Plot
       # ---------------------------
       ggplot(df, aes(x = Compound, y = Wert)) +
         geom_jitter(width = 0.15, size = 3) +
         stat_summary(fun = mean, geom = "crossbar", width = 0.5, colour = "red") +
         stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1),
                      geom = "errorbar", width = 0.25, colour = "red") +
         # ⭐ Sterne direkt über Punkten
         geom_text(data = stats,
                   aes(x = Compound, y = y_pos, label = sig),
                   size = 5) +
         geom_hline(yintercept = ctrl_mean, linetype = "dashed", color = "blue") +
         labs(x = "ZND Compounds [5µM]", y = "Huh7 Normalised-FI after 48h") +
         theme_bw() +
         theme(text = element_text(size = 14),axis.text.x = element_text(angle = 45, hjust = 1))