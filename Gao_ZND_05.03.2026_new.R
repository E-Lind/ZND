
    library(dplyr)
    library(tidyr)
    library(ggplot2)
    library(broom)
    library(purrr)
    library(tibble)
    library(tidyverse)
     
       vec_list <- list(
         c05 = c(13.87142581, 8.660724405, 9.743398289, 5.935372902),
         c11 = c(156.8697125, 111.9947466, 103.7600251),
         c12 = c(117.6427843, 82.19188128, 101.0346736,  118.3201221),
         c18 = c(24.04216028, 13.7700918, 16.71411143, 25.86617244),
         c25 = c(54.92769952, 32.67155114,  32.0795472,  32.45821639),
         c28 = c(105.0080334, 63.62109081, 99.94133294, 95.5093034),
         c31 = c(118.5121234, 99.6746645, 104.2346949, 91.47727652),
         c32 = c(83.63189088, 80.50120334, 76.09584064, 94.35196235),
         c34 = c(164.251095, 122.9228195,  115.4454363, 118.1761212),
         c38 = c(60.85840572,  53.96235975, 55.56770378,  53.17302115),
         c40 = c(121.2161414, 116.1227742,  95.51463676),
         c66 = c(92.61861746,  92.84261895,  77.6105174,  88.48525657), 
         c67 = c(61.66374442,  48.20232135, 46.10630738,  40.78360522),
         c69 = c(86.87457916,  78.04785365, 80.27720185, 102.5973506),   
         c70 = c(103.4026894, 67.77578517,68.19178795,  66.53844359), 
         c74 = c(-0.736671578, -0.960673071, -0.667337782, 3.567357116),
         c79 = c(91.31194208, 86.06924046,  82.61855079,  69.50379669),
         c80 = c(82.39988267, 65.48776992, 77.41851612,  89.01859346),
         ctrl = c(100, 68.52779019, 69.41312942, 58.84772565)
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
         labs(x = "ZND Compounds [5µM]", y = "Gaoua Normalised-FI after 48h") +
         theme_bw() +
         theme(text = element_text(size = 14),axis.text.x = element_text(angle = 45, hjust = 1))