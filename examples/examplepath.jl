""" 
    filepath=examplepath(filename)

Build the path to a file included in the Spasta's examples directory.
This function locates the directory and builds a valid path with the 
appropriate delimiter for the operating system in use (e.g., Windows, 
MacOS, Linux...)

### Arguments and returns

* filename : string -- name of the file (including the file extension)
* filepath : string -- full path to the file

### Examples

* For obtaining the path to the file for the first example:

```julia-repl
julia> filepath=examplepath("example1.md"); display(filepath);
```

### Dates & authors

* Modified December 01, 2026 -- Created December 01, 2026
* Patrick Bogaert

""" 
function examplepath(filename)

    examplesdir=@__DIR__
    filepath=joinpath(examplesdir,filename)
    
    return filepath
end
