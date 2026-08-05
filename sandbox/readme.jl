# Utilities : readme - display the content of the README.md file

"""
    readme()

Display the content of the REAMD.md file located at the root of 
the Spasta folder

### Dates & authors

* Modified April 12, 2026 -- Created April 12, 2026
* Patrick Bogaert

"""
function readme()

    contentdir=@__DIR__                 # get the path to the "readme.jl" function (see also @__FILE__)
    currentdir=pwd()                    # store the current path
    cd(contentdir)                      # switch to the right folder

    filename=joinpath("..","README.md")   # open README.md file and read its content
    f = open(filename, "r")
    str = read(f, String)       
    close(f)

    mdstr=Markdown.parse(str)           # parse the content in Markdown format
    println()
    display(mdstr)
    println()

    cd(currentdir)                      # switch back to the original folder

    return nothing
end