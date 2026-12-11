 suppressPackageStartupMessages({library(tidyverse); library(janitor)})
dir.create("data/processed", recursive=TRUE, showWarnings=FALSE)
dir.create("data/uscs", recursive=TRUE, showWarnings=FALSE)
parse_num <- readr::parse_number

places <- read_csv("data/input/PLACES__Local_Data.csv", col_types=cols(.default="c")) |>
  clean_names() |>
  filter(data_value_type_id=="AgeAdjPrv",
         measure_id %in% c("CANCER","MAMMOUSE","COLON_SCREEN","CHECKUP","ACCESS2",
                           "CSMOKING","OBESITY","DIABETES","LPA","BINGE"),
         str_detect(location_id,"^\\d{5}$")) |>
  transmute(fips=location_id, measure_id, value=parse_num(data_value)) |>
  group_by(fips,measure_id) |> summarise(value=first(value),.groups="drop") |>
  pivot_wider(names_from=measure_id,values_from=value,names_prefix="pl_")

chr_file <- "data/input/analytic_data2025_v3.csv"
hdr <- readLines(chr_file,n=2,warn=FALSE)
chr <- read_csv(chr_file,skip=if(grepl("fipscode",hdr[1],ignore.case=TRUE)) 0 else 1,
                col_types=cols(.default="c")) |> clean_names() |>
  filter(str_detect(fipscode,"^\\d{5}$"),countycode!="000") |>
  transmute(fips=fipscode,state,county,
    population=parse_num(v051_rawvalue),premature_death=parse_num(v001_rawvalue),
    life_expectancy=parse_num(v147_rawvalue),smoking=parse_num(v009_rawvalue),
    obesity=parse_num(v011_rawvalue),inactivity=parse_num(v070_rawvalue),
    uninsured=parse_num(v085_rawvalue),median_income=parse_num(v063_rawvalue),
    children_poverty=parse_num(v024_rawvalue),pct_rural=parse_num(v058_rawvalue),
    pm25=parse_num(v125_rawvalue),food_env_index=parse_num(v133_rawvalue),
    primary_care_per100k=parse_num(v004_rawvalue),pct_65_plus=parse_num(v053_rawvalue),
    pct_black=parse_num(v054_rawvalue),pct_hispanic=parse_num(v056_rawvalue)) |>
  distinct(fips,.keep_all=TRUE) |>

  mutate(across(c(smoking,obesity,inactivity,uninsured,children_poverty,pct_rural,
                  pct_65_plus,pct_black,pct_hispanic), ~ .x*100),
         primary_care_per100k = primary_care_per100k*100000)

zip <- "data/input/USCS-1999-2023-ASCII.zip"
county_file <- file.path("data/uscs","BYAREA_COUNTY.TXT")
if(!file.exists(county_file)) unzip(zip,files="BYAREA_COUNTY.TXT",exdir="data/uscs")
stopifnot(file.exists(county_file))
uscs <- read_delim(county_file,delim="|",
  col_select=c(STATE,AREA,AGE_ADJUSTED_RATE,COUNT,EVENT_TYPE,RACE,SEX,SITE,YEAR),
  col_types=cols(.default=col_character()),show_col_types=FALSE) |> clean_names() |>
  filter(event_type %in% c("Incidence","Mortality"),race=="All Races",
         sex=="Male and Female" | (sex=="Female" & site=="Female Breast")) |>
  mutate(fips=str_extract(area,"(?<=\\()[0-9]{5}(?=\\))"),rate=parse_num(age_adjusted_rate),
         count=parse_num(count),site=str_remove_all(site,"</?i>")) |> filter(!is.na(fips))

site_rates <- uscs |> filter(site!="All Cancer Sites Combined", site!="Male and Female Breast") |>   
  group_by(fips,site,event_type,year) |>
  summarise(rate=first(rate[!is.na(rate)],default=NA_real_),.groups="drop")
all_rates <- uscs |> filter(site=="All Cancer Sites Combined") |>
  group_by(fips,event_type) |>
  summarise(rate=first(rate[!is.na(rate)],default=NA_real_),
            count=first(count[!is.na(count)],default=NA_real_),.groups="drop") |>
  pivot_wider(names_from=event_type,values_from=c(rate,count),
              names_glue="cancer_{tolower(.value)}_{tolower(event_type)}")

regions <- tibble(state=c(state.abb,"DC"),region=c(as.character(state.region),"South"))
dat <- chr |> left_join(places,by="fips") |> left_join(all_rates,by="fips") |>
  left_join(regions,by="state") |>
  mutate(rural_class=cut(pct_rural,c(-Inf,25,50,Inf),labels=c("Mostly urban","Mixed","Mostly rural")),
         income_group=factor(ntile(median_income,3),levels=1:3,labels=c("Low income","Middle income","High income")),
         uninsured_group=factor(ntile(uninsured,3),levels=1:3,labels=c("Low uninsured","Mid uninsured","High uninsured")))

trends <- read_csv("data/input/chr_trends_csv_2025.csv",col_types=cols(.default="c")) |>
  clean_names() |> filter(measurename=="Premature death",countycode!="000",state!="US") |>
  mutate(rate=parse_num(rawvalue),start_year=as.integer(str_extract(yearspan,"^[0-9]{4}"))) |>
  left_join(regions,by="state") |> filter(!is.na(region),!is.na(rate))

write_csv(dat,"data/processed/county_joined.csv",na="")
write_csv(site_rates,"data/processed/cancer_by_county_site.csv",na="")
write_csv(trends,"data/processed/chr_premature_death_trends.csv",na="")
message("CHR counties: ",nrow(chr),"; PLACES counties: ",nrow(places),
        "; USCS county FIPS: ",n_distinct(uscs$fips),"; joined incidence: ",
        sum(!is.na(dat$cancer_rate_incidence)),"; joined mortality: ",
        sum(!is.na(dat$cancer_rate_mortality)))


state_file <- file.path("data/uscs","BYAREA.TXT")
if(!file.exists(state_file)) {
  existing_state_file <- file.path("data/input/USCS-1999-2023-ASCII","BYAREA.TXT")
  if(file.exists(existing_state_file)) {
    state_file <- existing_state_file
  } else {
    unzip(zip,files="BYAREA.TXT",exdir="data/uscs")
  }
}
stopifnot(file.exists(state_file))
state_names <- c(state.name,"District of Columbia")
state_year <- read_delim(state_file,delim="|",
    col_select=c(AREA,AGE_ADJUSTED_RATE,COUNT,EVENT_TYPE,POPULATION,RACE,SEX,SITE,YEAR),
    col_types=cols(.default=col_character()),show_col_types=FALSE) |> clean_names() |>
  filter(area %in% state_names,race=="All Races",sex=="Male and Female",
         site=="All Cancer Sites Combined",event_type %in% c("Incidence","Mortality")) |>
  mutate(year=as.integer(parse_num(year)),rate=parse_num(age_adjusted_rate),
         population=parse_num(population)) |>
  filter(!is.na(year),!is.na(rate)) |>
  left_join(tibble(area=state_names,state=c(state.abb,"DC"),
                   region=c(as.character(state.region),"South")),by="area") |>
  select(state_name=area,state,region,year,event_type,rate,population)
write_csv(state_year,"data/processed/cancer_by_state_year.csv",na="")
message("State-year rows: ",nrow(state_year),"; states: ",n_distinct(state_year$state),
        "; years: ",min(state_year$year)," to ",max(state_year$year))


for (app in c("cancer_explorer","screening_gap")) {
  dir.create(file.path("apps",app,"data"), recursive=TRUE, showWarnings=FALSE)
  file.copy(c("data/processed/county_joined.csv","data/processed/cancer_by_county_site.csv"),
            file.path("apps",app,"data"), overwrite=TRUE)
}
