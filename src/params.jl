using ArgParse

function parse_commandline()
    s = ArgParseSettings(description = "A solver to the Harmonious Coloring problem")

    @add_arg_table! s begin
        "filein"
            help = "Path to the file that contains the input graph"
            required = true
        
        "fileout"
            help = "Path to the file in which the output will be written"
            required = true
        
        "option"
            help = "Desired option to create the model"
            required = true
            range_tester = (x -> x in [
                # standard options
                "STD","STDN",
                # rep options
                "PURE","PUREN",
                # areo options
                "CSEQ", "DMAX", "GCSEQ", "MAX", "MAXN", "MAX2","MIN",
                "ONECMAX","ONECDMAX", "ONEGCDMAX"
            ])
        
        ["--cut", "-c"]
            help = "Which cut is desired to be used (0 or leave blank to no cut)"
            default = 0
            arg_type = Int
            range_tester = (x -> x >= 0)

        ["--all_vertices", "-a"]
            help = "Behavior after find a new cut: 0 (stop), 1 (continue fol all vertices)"
            default = 0
            arg_type = Int
            range_tester = (x -> x == 0 || x == 1)

        ["--search", "-s"]
            help = "Whether the search of new cuts is greedy or exact (LP)"
            default = "LP"
            range_tester = (x -> x in ["LP", "greedy"])

        ["--skip_vertices", "-S"]
            help = "How many nodes will not search new cuts after a node search new cuts (0 = always try, -1 = just on the root)"
            arg_type = Int
            default = 0
            range_tester = (x -> -1<=x)

        ["--fraction_vertices", "-f"]
            help = "The fraction of the vertices that will be tested to find new cuts"
            arg_type = Float64
            default = 1.0
            range_tester = (x -> 0.0 <= x <= 1.0)

        ["--timelimit", "-t"]
            help = "The time limit of the model, in seconds"
            arg_type = Int
            default = 3600
            range_tester = (x -> x>0)
        
        ["--memlimit", "-m"]
            help = "The memory limit of the model, in gigabytes"
            arg_type = Float64
            default = 6
            range_tester = (x -> x>0)

        ["--threads", "-T"]
            help = "Number of threads that gurobi is allowed to use (0 = all virtual processors (max 32), -1 = really all virtual processors)"
            arg_type = Int
            default = 1
            range_tester = (x -> -1 <= x && x <= 1024)

        ["--min_vertices", "-v"]
            help = "Minimum number of vertices the graph must have to execute. The program will return 0 if it is below. Used to run scripts"
            arg_type = Int
            default = 0

        ["--max_vertices", "-V"]
            help = "Maximum number of vertices the graph must have to execute. The program will return 0 if it is above. Used to run scripts"
            arg_type = Int
            default = typemax(Int)

        ["--cover_function", "-C"]
            help = "Function used to compute the edge clique cover of the graph. Options: greedy, seq, max, min"
            default = "max"
            range_tester = (x -> x in ["greedy","seq","max","min"])
    end

    return parse_args(s)
end

function print_args(pm::Dict{String,Any})
    println("Arguments:")
    for (arg, val) in pm
        println("  $arg  =>  $val")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    pm = parse_commandline()
    print_args(pm)
end