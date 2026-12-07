
data_file_list = list.files(pattern = "*.csv$", full.names = TRUE)

for(file in data_file_list){
  dat = read.csv(file)
  dat$RHO = 1 - dat$RHO
  write.table(dat, file = file.path("reparam", file), row.names = FALSE, sep = ",")
}
