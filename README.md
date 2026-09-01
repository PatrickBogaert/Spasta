<img src="./images/logo&text.png" width=400px>

---

# Spasta.jl - Spatial & Space-time Statistical Data Processing

**Spasta.jl** is a Julia package for conducting spatial and space-time data analysis, modeling and prediction. Read more about [what Spasta.jl is](./doc/index.md) and what are the topics covered by the package.  

## Getting started

First, download the [zip archive](https://github.com/PatrickBogaert/Spasta/archive/refs/heads/master.zip) and unzip it wherever you wish in your file system. Make sure that the unzipped directory is named `Spasta`, as this is required for a proper installation (change its name if this is not the case).

Start Julia now. To use **Spasta.jl**, you just have to add it as a package. Type first `]` to enter the package mode and add it with 
```julia
pkg> add dirpath/Spasta
```
where `dirpath` is the place where the `Spasta` directory is located in your file system. When this is done, leave the package mode (type backspace) and load the package in Julia with
```julia
julia> using Spasta
```
You can now get an overview of the themes and functionalities covered by **Spasta.jl** by typing
```julia
julia> content();
```
All the listed functions are extensively documented. Use the regular `?` help in Julia REPL to access this documentation. You can also run some [examples](./examples/index.md) that illustrate the use of a selected panel of them based on a few [datasets](./datasets/index.md). See also the [documentation](./doc/index.md) for more information about technical details.

## Current development

**Spasta.jl** is a fully functional and documented package. Currently, it is not yet registered as an official Julia package, as it is undergoing a process of extensive testing. See the [version history](./VERSION.md) for more details about the progress. Please report bugs, typos, comments and questions to patrick dot bogaert at uclouvain dot be.

## License and credits

**Spasta.jl** is entirely written in [Julia](https://julialang.org). It is freely distributed under the [MIT license](./LICENSE.md), and [credit](./CREDITS.md) should be given to the numerous people who contributed at various stages of this project.
