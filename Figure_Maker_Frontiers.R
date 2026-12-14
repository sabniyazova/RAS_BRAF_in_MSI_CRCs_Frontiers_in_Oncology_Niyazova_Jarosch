# Figure Maker Manuscript Frontiers in Oncology

library(magick)

# Figure 1 

img_a <- image_read("Figure1A.jpg") |>
  image_scale("3000x2500!") |>
  image_annotate(
    text = "A",
    size = 150,
    gravity = "northwest",
    location = "+15+10",
    color = "black",
    weight = 300
  ) 

img_b <- image_read("Figure1B.jpg") |>
  image_scale("3000x2500!") |>
  image_annotate(
    text = "B",
    size = 150,
    gravity = "northwest",
    location = "+15+10",
    color = "black",
    weight = 300
  ) 

img_c <- image_read("Figure1C.jpg") |>
  image_scale("3000x2500!") |>
  image_annotate(
    text = "C",
    size = 150,
    gravity = "northwest",
    location = "+15+10",
    color = "black",
    weight = 300
  ) 

combined <- image_append(c(img_a, img_b, img_c), stack = FALSE)

image_write(
  combined,
  "Figure1_combined.jpg",
  format = "jpg",
  density = 1200
)

# Figure 2 

# 2A, 2B stage I-II vs. III vs. IV OS/PFS

img_a <- image_read("Figure2A.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "A",
    size = 300,
    gravity = "northwest",
    location = "+150+50",
    color = "black",
    weight = 300
  ) 

img_b <- image_read("Figure2B.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "B",
    size = 300,
    gravity = "northwest",
    location = "+150+50",
    color = "black",
    weight = 300
  ) |>
  image_annotate(
    text = "***",       
    size = 100,            
    gravity = "northwest",
    location = "+3260+650", 
    color = "black",
    weight = 300
  )

combined <- image_append(c(img_a, img_b), stack = FALSE)

image_write(
  combined,
  "Figure2AB_combined.jpg",
  format = "jpg",
  density = 1200
)

# 2C, 2D stage BRAF-mut vs. BRAF-wt OS/PFS

img_c <- image_read("Figure2C.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "C",
    size = 300,
    gravity = "northwest",
    location = "+150+50",
    color = "black",
    weight = 300
  ) |>
  image_annotate(
    text = "**",          
    size = 100,           
    gravity = "northwest",
    location = "+3515+650",  
    color = "black",
    weight = 300
  )

img_d <- image_read("Figure2D.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "D",
    size = 300,
    gravity = "northwest",
    location = "+150+50",
    color = "black",
    weight = 300
  ) 

combined <- image_append(c(img_c, img_d), stack = FALSE)

image_write(
  combined,
  "Figure2CD_combined.jpg",
  format = "jpg",
  density = 1200
)

# 2E, 2F stage KRAS-mut vs. KRAS-wt OS/PFS

img_e <- image_read("Figure2E.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "E",
    size = 300,
    gravity = "northwest",
    location = "+150+50",
    color = "black",
    weight = 300
  ) 


img_f <- image_read("Figure2F.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "F",
    size = 300,
    gravity = "northwest",
    location = "+150+50",
    color = "black",
    weight = 300
  ) 

combined <- image_append(c(img_e, img_f), stack = FALSE)

image_write(
  combined,
  "Figure2EF_combined.jpg",
  format = "jpg",
  density = 1200
)

# Combining Figure 2AB, 2CD, 2EF

img_ab <- image_read("Figure2AB_combined.jpg")
img_cd <- image_read("Figure2CD_combined.jpg")
img_ef <- image_read("Figure2EF_combined.jpg")

combined <- image_append(c(img_ab, img_cd, img_ef), stack = TRUE)

image_write(
  combined,
  "Figure2_combined.jpg",
  format = "jpg",
  density = 1200
)

# Figure 3 

# 3A, 3B OS + PFS

img_a <- image_read("Figure3A.jpg") |>
  image_scale("4252x2500!") |>
  image_annotate(
    text = "A",
    size = 220,
    gravity = "northwest",
    location = "+70+20",
    color = "black",
    weight = 300
  ) |>
  image_annotate(
    text = "**",         
    size = 100,            
    gravity = "northwest",
    location = "+2625+250",  
    color = "black",
    weight = 300
  )

img_b <- image_read("Figure3B.jpg") |>
  image_scale("4252x2500!") |>
  image_annotate(
    text = "B",
    size = 220,
    gravity = "northwest",
    location = "+70+20",
    color = "black",
    weight = 300
  ) |>
  image_annotate(
    text = "**",          
    size = 100,           
    gravity = "northwest",
    location = "+2525+250",  
    color = "black",
    weight = 300
  )

combined <- image_append(c(img_a, img_b), stack = FALSE)

image_write(
  combined,
  "Figure3AB_combined.jpg",
  format = "jpg",
  density = 1200
)

# 3C, 3D OS + PFS

img_c <- image_read("Figure3C.jpg") |>
  image_scale("4252x2500!") |>
  image_annotate(
    text = "C",
    size = 220,
    gravity = "northwest",
    location = "+70+20",
    color = "black",
    weight = 300
  ) 

img_d <- image_read("Figure3D.jpg") |>
  image_scale("4252x2500!") |>
  image_annotate(
    text = "D",
    size = 220,
    gravity = "northwest",
    location = "+70+20",
    color = "black",
    weight = 300
  ) |>
  image_annotate(
    text = "***",          
    size = 100,           
    gravity = "northwest",
    location = "+2525+250", 
    color = "black",
    weight = 300
  )

combined <- image_append(c(img_c, img_d), stack = FALSE)

image_write(
  combined,
  "Figure3CD_combined.jpg",
  format = "jpg",
  density = 1200
)

# Combining Figure 3AB, 3CD

img_ab <- image_read("Figure3AB_combined.jpg")
img_cd <- image_read("Figure3CD_combined.jpg")

combined <- image_append(c(img_ab, img_cd), stack = TRUE)

image_write(
  combined,
  "Figure3_combined.jpg",
  format = "jpg",
  density = 1200
)

# Figure 5

img_a <- image_read("Figure5A.jpg") |>
  image_scale("4252x2500!") |>
  image_annotate(
    text = "A",
    size = 230,
    gravity = "northwest",
    location = "+70+20",
    color = "black",
    weight = 300
  ) |>
  image_annotate(
    text = "*",       
    size = 100,          
    gravity = "northwest",
    location = "+2190+240",  
    color = "black",
    weight = 300
  )

img_b <- image_read("Figure5B.jpg") |>
  image_scale("4252x2500!") |>
  image_annotate(
    text = "B",
    size = 230,
    gravity = "northwest",
    location = "+70+20",
    color = "black",
    weight = 300
  ) 

combined <- image_append(c(img_a, img_b), stack = FALSE)

image_write(
  combined,
  "Figure5_combined.jpg",
  format = "jpg",
  density = 1200
)

# Supplementary Figure 1 

img_a <- image_read("Supp_Figure_1A.jpg") |>
  image_scale("3000x2500!") |>
  image_annotate(
    text = "A",
    size = 150,
    gravity = "northwest",
    location = "+15+10",
    color = "black",
    weight = 300
  ) 

img_b <- image_read("Supp_Figure_1B.jpg") |>
  image_scale("3000x2500!") |>
  image_annotate(
    text = "B",
    size = 150,
    gravity = "northwest",
    location = "+15+10",
    color = "black",
    weight = 300
  ) 

img_c <- image_read("Supp_Figure_1C.jpg") |>
  image_scale("3000x2500!") |>
  image_annotate(
    text = "C",
    size = 150,
    gravity = "northwest",
    location = "+15+10",
    color = "black",
    weight = 300
  ) 

combined <- image_append(c(img_a, img_b, img_c), stack = FALSE)

image_write(
  combined,
  "Supp_Figure1_combined.jpg",
  format = "jpg",
  density = 1200
)

# Supplementary Figure 2

# Supp. Figure 2A, 2B stage I-II vs. III vs. IV OS/PFS

img_a <- image_read("Supp_Figure_2A.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "A",
    size = 250,
    gravity = "northwest",
    location = "+120+50",
    color = "black",
    weight = 300
  ) 

img_b <- image_read("Supp_Figure_2B.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "B",
    size = 250,
    gravity = "northwest",
    location = "+120+50",
    color = "black",
    weight = 300
  ) |>
  image_annotate(
    text = "***",     
    size = 100,           
    gravity = "northwest",
    location = "+3650+650", 
    color = "black",
    weight = 300
  )

combined <- image_append(c(img_a, img_b), stack = FALSE)

image_write(
  combined,
  "Supp_Figure_2AB_combined.jpg",
  format = "jpg",
  density = 1200
)

# Supp. Figure 2C, 2D stage BRAF-mut vs. BRAF-wt OS/PFS

img_c <- image_read("Supp_Figure_2C.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "C",
    size = 250,
    gravity = "northwest",
    location = "+120+50",
    color = "black",
    weight = 300
  )

img_d <- image_read("Supp_Figure_2D.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "D",
    size = 250,
    gravity = "northwest",
    location = "+120+50",
    color = "black",
    weight = 300
  ) 

combined <- image_append(c(img_c, img_d), stack = FALSE)

image_write(
  combined,
  "Supp_Figure_2CD_combined.jpg",
  format = "jpg",
  density = 1200
)

# Supp. Figure 2E, 2F stage KRAS-mut vs. KRAS-wt OS/PFS

img_e <- image_read("Supp_Figure_2E.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "E",
    size = 250,
    gravity = "northwest",
    location = "+120+50",
    color = "black",
    weight = 300
  )

img_f <- image_read("Supp_Figure_2F.jpg") |>
  image_scale("4252x3500!") |>
  image_annotate(
    text = "F",
    size = 250,
    gravity = "northwest",
    location = "+120+50",
    color = "black",
    weight = 300
  ) 

combined <- image_append(c(img_e, img_f), stack = FALSE)

image_write(
  combined,
  "Supp_Figure_2EF_combined.jpg",
  format = "jpg",
  density = 1200
)

# Combining Supplementary Figures 2AB, 2CD, 2EF

img_ab <- image_read("Supp_Figure_2AB_combined.jpg")
img_cd <- image_read("Supp_Figure_2CD_combined.jpg")
img_ef <- image_read("Supp_Figure_2EF_combined.jpg")

combined <- image_append(c(img_ab, img_cd, img_ef), stack = TRUE)

image_write(
  combined,
  "Supp_Figure_2_combined.jpg",
  format = "jpg",
  density = 1200
)