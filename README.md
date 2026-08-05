<img src="./images/logo&text.png" width=400px>

---

# Spasta.jl - Spatial & Space-time Statistical Data Processing

This is the readme file about **Spasta.jl**, a set of tools for doing spatial and space-time data analysis, modeling and prediction using Julia. Discover first [what Spasta.jl is](./doc/index.md) in more details and what are the topics covered by these tools.  

## Getting started

To use **Spasta.jl**, you must first include in Julia the corresponding file for the module with 
```julia
julia> include("dirpath/Spasta/src/Spasta.jl")
```
where `dirpath` is the path to access the directory named `Spasta` in your file system. When this is done, load the module with
```julia
julia> using Main.Spasta
```
If you need to get the `path` string to this `Spasta` directory, type
```julia
julia> path=spastapath()
```
You can also get an overview of the themes and functionalities that **Spasta.jl** is covering by typing
```julia
julia> content();
```
All functions that are listed are extensively documented. Use the regular `?` help in Julia REPL for accessing this documentation. You can also run some [examples](./examples/index.md) that illustrate the use of a selected panel of them based on few [datasets](./datasets/index.md).

## Current development

**Spasta.jl** is fully documented but is currently an unregistred Julia module, as it undergoes a phase of testing prior to its future registration as an official package. See the [versions information](./VERSION.md) for more details about the progress. See also the [documentation](./doc/index.md) for more information about technical details.

Please report bugs, typos, comments and questions to patrick dot bogaert at uclouvain dot be.

## License and credits

**Spasta.jl** is entirely written in [Julia](https://julialang.org). It is freely distributed under the [MIT license](./LICENSE.md), and [credits](./CREDITS.md) should be given to numerous people for their helpful contributions at various stages of this project.
