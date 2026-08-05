<img src="./images/logo&text.png" width=400px>

---

# Spasta.jl - Spatial & Space-time Statistical Data Processing

**Spasta.jl** is a Julia package for conducting spatial and space-time data analysis, modeling and prediction. Discover [what Spasta.jl is](./doc/index.md) in more details and what are the topics covered by the package.  

## Getting started

Download first the [zip archive](https://github.com/PatrickBogaert/Spasta/archive/refs/heads/master.zip) and unzip it at the place you wish in your file system. Make sure that the unzipped directory is named `Spasta`, as this is required for a proper installation. Change its name if it is not the case and start Julia.

To use **Spasta.jl**, you just have to include in Julia the corresponding file for the module, with 
```julia
julia> include("dirpath/Spasta/src/Spasta.jl")
```
where `dirpath` is the path where the `Spasta` directory is located in your file system. When this is done, load the module with
```julia
julia> using Main.Spasta
```
If case you need to automatically get the `path` string to the `Spasta` directory, type
```julia
julia> path=spastapath()
```
You can get an overview of the themes and functionalities that **Spasta.jl** is covering by typing
```julia
julia> content();
```
All functions that are listed are extensively documented. Use the regular `?` help in Julia REPL for accessing this documentation. You can also run some [examples](./examples/index.md) that illustrate the use of a selected panel of them based on few [datasets](./datasets/index.md). See also the [documentation](./doc/index.md) for more information about technical details.

## Current development

**Spasta.jl** is a fully functional and documented package, but it is currently not registered as an official Julia package as it currently undergoes a phase of testing prior to this registration. See the [versions information](./VERSION.md) for more details about the progress. Please report bugs, typos, comments and questions to patrick dot bogaert at uclouvain dot be.

## License and credits

**Spasta.jl** is entirely written in [Julia](https://julialang.org). It is freely distributed under the [MIT license](./LICENSE.md), and [credits](./CREDITS.md) should be given to numerous people for their helpful contributions at various stages of this project.
