""" 
    filepath=datasetpath(filename)

Build the path to a dataset file included in the Spasta's datasets directory.
This function locates the directory and builds a valid path with the appropriate 
delimiter for the operating system in use (e.g., Windows, MacOS, Linux...)

### Arguments and returns

* filename : string -- name of the file (including the file extension)
* filepath : string -- full path to the file

### Examples

* For obtaining the path to the Wolcamp aquifer dataset :

```julia-repl
julia> filepath=datasetpath("WolfcampAquifer.csv"); display(filepath);
```

### Dates & authors

* Modified July 14, 2026 -- Created July 06, 2026
* Patrick Bogaert

""" 
function datasetpath(filename)

    datasetsdir=@__DIR__
    filepath=joinpath(datasetsdir,filename)
    
    return filepath
end