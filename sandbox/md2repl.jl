"""
    md2repl(filename)

Read a Markdown (*.md) file and parse its content to REPL

"""
function md2repl(filename)

    f = open(filename, "r")
    str = read(f, String)       
    close(f)

    mdstr=Markdown.parse(str)
    println()
    display(mdstr)
    println()
    
    return nothing
end

#---- Test 

funcpwd=@__DIR__
cd(funcpwd)
cd("..")
docpwd=pwd()
filename=joinpath(docpwd,"README.md")
md2repl(filename)