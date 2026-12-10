# code by A Fredston (consulted with AI on whether there was a nicer way to do this; it did not think of one)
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

if(!file.exists(here("gbif_taxonomic_matching.csv"))){

  
  wormsboop <- get_wormsid(gbif_spp, accepted=TRUE) # with accepted=TRUE, I get prompted for a lot fewer questions. when the function only finds subspecies with no parent species, I entered NA which forces it to return a "no match". I'm not comfortable guessing which subspecies is the right one. 
  
gbif_tax <- gbif_out |> 
  select(species, scientificName) |> 
  left_join(data.frame("species" = gbif_spp, "wormsid" = as.vector(wormsboop)), by="species")

write_csv(gbif_tax, here("gbif_taxonomic_matching.csv"))
} else {
  gbif_tax <- read_csv(here("gbif_taxonomic_matching.csv"))
}

sealifebase_all <- fb_tbl("species", "sealifebase") |> 
  select(Sp2000_NameCode, Sp2000_HierarchyCode, SpecCode, Genus, Species, Author, SpeciesRefNo, FBname, FamCode, Subfamily, GenCode, TaxIssue, Remark) |> # most of these are not relevant now but just saving the list of taxonomy-related columns in case we want them later 
  distinct() |> 
  mutate(species = paste(Genus, Species, sep=" "))

sealifebase_spp <- sealifebase_all$species

# I'm not running the below because there are >100k species in this list; it would take a VERY long time
# wormsboop2 <- get_wormsid(sealifebase_spp, accepted=TRUE)

# instead let's just try the minimum intersect: 

sharedspp <- intersect(sealifebase_spp, gbif_tax$species)

length(sharedspp) / nrow(gbif_tax) # 56.9% coverage from brute force approach 

shareddat <- data.frame(species = sharedspp) |> 
  left_join(gbif_tax, by="species") |> 
  left_join(sealifebase_all |> select(SpecCode, species), by="species")

# now let's get the traits for those species 

# there are two ways to do this: in the main table returned, and in the other tables

# main table: 
slb_traits_main <- fb_tbl("species", "sealifebase") |> 
  filter(SpecCode %in% shareddat$SpecCode) |> 
  select(Fresh, Brack, Saltwater, Land, BodyShapeI, DemersPelag, Amphibious, DepthRangeShallow, DepthRangeDeep, LongevityWild, Length) # chosen because these are relevant and not empty! 

fb_tables(server="sealifebase") 
# worth reading through the list of >200 
# let's explore a few that sound relevant 
# commented out ones were empty or had almost no data 

t_spawning <- fb_tbl("spawning", server="sealifebase")  |> 
  filter(SpecCode %in% shareddat$SpecCode) 
t_reproduc <- fb_tbl("reproduc", server="sealifebase")|> 
  filter(SpecCode %in% shareddat$SpecCode) 
# t_myersrecruitmentdatabase <- fb_tbl("myersrecruitmentdatabase", server="sealifebase")
t_maturity <- fb_tbl("maturity", server="sealifebase")|> 
  filter(Speccode %in% shareddat$SpecCode)# note typo in column name

# t_larvdyn <- fb_tbl("larvdyn", server="sealifebase")
# t_larvalswimspeed <- fb_tbl("larvalswimspeed", server="sealifebase")
# t_larvalnurserysystem <- fb_tbl("larvalnurserysystem", server="sealifebase")
# t_larvaepresence <- fb_tbl("larvaepresence", server="sealifebase")
t_larvae <- fb_tbl("larvae", server="sealifebase")|> 
  filter(SpecCode %in% shareddat$SpecCode) 
t_fecundity <- fb_tbl("fecundity", server="sealifebase")|> 
  filter(SpecCode %in% shareddat$SpecCode) 
t_estimatedepth <- fb_tbl("estimatedepth", server="sealifebase") |> filter(Speccode %in% shareddat$SpecCode)# note typo in column name

t_eggs <- fb_tbl("eggs", server="sealifebase")|> 
  filter(Speccode %in% shareddat$SpecCode)# note typo in column name
# t_eggnurserysystem <- fb_tbl("eggnurserysystem", server="sealifebase")
# t_eggdev <- fb_tbl("eggdev", server="sealifebase")
t_ecology <- fb_tbl("ecology", server="sealifebase")|> 
  filter(SpecCode %in% shareddat$SpecCode) 
