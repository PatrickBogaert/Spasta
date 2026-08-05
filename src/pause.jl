# Utilities : pause - pause the execution, display a message and wait for Enter

"""
    pause(;msg="Press Enter to continue...",color=:blue)

Pause the execution, display a chosen message in color
and wait for Enter key to be pressed.

### Optional arguments

* msg : string -- message to be displayed (default value is "Press Enter to continue...")
* color : symbol -- color to be used for the message (default value is :blue)

### Examples

* Using the default values for msg and color :

```julia-repl
julia> pause()
```
* Using customized values for msg and color :

```julia-repl
julia> pause(msg="Waiting...",color=:red)
```

### Dates & authors

* Modified July 04, 2026 -- Created circa March, 2026
* Patrick Bogaert

"""
function pause(;msg="Press Enter to continue... ",color=:blue)

    print("\n")
    printstyled(msg," ";color) 
    readline()
 
    return nothing
end