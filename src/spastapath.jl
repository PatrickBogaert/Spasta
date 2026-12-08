# Utilities : spastapath - get the full installation path of the Spasta package

""" 
    path=spastapath()

Build the path to the directory for the Spasta package. This function locates 
the directory and builds a valid path with the appropriate delimiter for the 
operating system in use (e.g., Windows, MacOS, Linux...)

### Arguments and returns

* path : string -- full path to the Spasta directory

### Examples

* For obtaining the path to the images directory (a subdirectory of Spasta's directory) 
  and listing its content:
```julia-repl
julia> path=spastapath(); imagespath=joinpath(path,"images");
       ls=readdir(imagespath); display(ls);
```

* For obtaining the path to the examples directory (a subdirectory of Spasta's directory 
  too) and listing its content:
```julia-repl
julia> path=spastapath(); examplespath=joinpath(path,"examples");
       ls=readdir(examplespath); display(ls);
```

The various examples and the corresponding datasets that are used in these examples 
are stored in distinct subdirectories of the Spasta's directory too. For the sake 
of convenience, the functions `examplepath()` and `datasetpath()` provide directly 
the corresponding paths.

### Dates & authors

* Modified December 01, 2026 -- Created July 06, 2026
* Patrick Bogaert

""" 
function spastapath()

    currentdir=pwd()        # store path to current directory
    spastapathdir=@__DIR__  # get path to spastapath() function (same directory as Spasta.jl)
    cd(spastapathdir)       # change to that directory...
    cd("..")                # ... and move up one level
    path=pwd()              # get the path to the Spasta directory
    cd(currentdir)          # go back to the initial directory
    
    return path
end