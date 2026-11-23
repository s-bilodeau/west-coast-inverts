# code by A Fredston
library(tidyverse)
library(here)
library(rfishbase)
library(taxize)

# what species do we have and what fields?
gbif_out <- read_csv(here("AllWestCoastSppSummarized.csv"))

colnames(gbif_out)

# we need to get to the fields in fishbase/sealifebase, which include WoRMS_ID 

# let's check that is true: 
sealifebase_test <- fb_tbl("species", "sealifebase") %>% 
  mutate(sci_name = paste(Genus, Species)) %>%
  filter(sci_name == "Mytilus californianus")
colnames(sealifebase_test)
         
# it looks like the sealifebase entries don't necessarily include a worms ID, even if the fishbase ones do. they do have a "SpecCode" but we have no way to cross-reference that with another taxonomic backbone without a WORMS code. so, let's do this from scratch... 

sealifebase_all <- fb_tbl("species", "sealifebase")
# aha, they DO have Catalog of Life codes! 
sealifebase_sp2000 <- sealifebase_all$Sp2000_NameCode

get_
