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

# drop NAs first, the taxize functions will fail on them 
gbif_spp <- gbif_out |> 
  filter(!is.na(species)) |> 
  pull(species) |> 
  unique()

gbif_sciname <- gbif_out |> 
  filter(!is.na(scientificName)) |> 
  pull(scientificName) |> 
  unique()

# note that the below requires a lot of user input to decide between taxonomic synonyms 
wormsboop <- get_wormsid(gbif_spp, accepted=TRUE) # with accepted=TRUE, I get prompted for a lot fewer questions. when the function only finds subspecies with no parent species, I entered NA which forces it to return a "no match". I'm not comfortable guessing which subspecies is the right one. 

gbif_tax <- gbif_out |> 
  select(species, scientificName) |> 
  left_join(data.frame("species" = gbif_spp, "wormsid" = as.vector(wormsboop)), by="species")

write_csv(gbif_tax, here("gbif_taxonomic_matching.csv"))

# 
# itisboop <- get_tsn(gbif_sciname)
# 
# sealifebase_all <- fb_tbl("species", "sealifebase")
# # aha, they DO have Catalog of Life codes! 
# sealifebase_sp2000 <- sealifebase_all$Sp2000_NameCode
# 
# get_
