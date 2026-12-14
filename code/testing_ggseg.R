library(tidyverse)
library(ggseg)

testing <- brainnetome()$core %>%
  mutate(
    pct = runif(1)
  )

ggplot(testing) + 
  geom_brain(
    atlas = brainnetome(), 
    position = position_brain(hemi ~ view), 
    aes(fill = pct)
  )

ggplot() + 
  geom_brain(
    data = testing,
    atlas = brainnetome(), 
    position = position_brain(hemi ~ view), 
    aes(fill = pct)
  )
