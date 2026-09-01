# Utilities : spastapath - get the full installation path of the Spasta package

""" 
    path=spastapath()

Build the path to the directory for the Spasta package. This function locates the directory 
and builds a valid path with the right delimiter for the operating system 
in use (e.g., Windows, MacOS, Linux...)

### Arguments and returns

* path : string -- full path to the Spasta directory

### Examples

* For obtaining the path to the images directory (a subdirectory of Spasta's directory) 
  and listing its content:
```julia-repl
julia> path=spastapath(); imagespath=joinpath(path,"images");
       ls=readdir(imagespath);display(ls);
```

### Dates & authors

* Modified July 06, 2026 -- Created July 06, 2026
* Patrick Bogaert

""" 
function spastapath()

    spastapathdir=@__DIR__
    cd(spastapathdir)
    cd("..")
    path=pwd()
    
    return path
end