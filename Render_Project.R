# function for rendering and displaying times
rmd_render <- function(rmd_file, out_format = "html_document"){
  print(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " Now rendering ", rmd_file, "..."))
  
  # set the output dir
  dir_out <- paste0(getwd(), "/output")
  
  # render the current markdown file as an HTML file
  rmarkdown::render(
    input = rmd_file,
    output_dir = dir_out,
    output_format = out_format
  )
  print(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " Rendering finished, saved as ", out_format, "."))
}

# render all .Rmd files in the source directory
for (rmd_file in list.files(getwd(), pattern = ".Rmd")){
  rmd_render(rmd_file)
}

# clear the workspace again
rm(list = ls())