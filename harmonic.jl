include("src/graph.jl")
include("src/set.jl")
include("src/model.jl")
include("src/validation.jl")

mutable struct Param
    filein::String
    fileout::String
    option::String
end


function readParam(x)
    if length(x) < 3
        return Param("grafo1.col", "saida.txt", "NO")
    end
    return Param(x[1], x[2], x[3])
end


pm = readParam(ARGS)
println(pm)


if pm.option == "NO"
    println("INVALID NUMBER OF ARGUMENTS!")
else
    mdl = devnull
    y = devnull
    order = devnull
    fin = open(pm.filein,"r")
    fout = open(pm.fileout, "a")
    println(pm.filein)
    g = readGraph(fin)
    close(fin)

    
    # inicio minhas mudanças pra teste
    if g.n!=50
        exit(0)
    end

    # g = N2(g)

    # println("\nGraph with $(g.n) vertices and $(g.m) edges")

    # start = time()
    # size = length(max_clique(g,[i for i in 1:g.n]))
    # endt = time()-start

    # println("Size of the biggest clique in G: $size, founded in $endt seconds")

    # start = time()
    # size = length(max_clique_greedy(g,[i for i in 1:g.n]))
    # endt = time()-start

    # println("Size of the biggest clique in G: $size, founded in $endt seconds")

    # return 0

    # g2 = N2(g)

    # start = time()
    # size = length(max_clique_greedy(g2,[i for i in 1:g.n]))
    # endt = time()-start

    # println("Size of the biggest clique in G2: $size, founded in $endt seconds")
    
    # for i=1:200
    #     println("My function2: $(length(cover)) cliques, with $(endt-start) seconds")
    # end
    #     start = time()
    #     cover = clique_edge_cover(random_distinct_subset(g.n),g)
    #     endt = time()
    # println("STD function: $(length(cover)) cliques, with $(endt-start) seconds")

    # cover = my_clique_edge_cover([i for i=1:g.n],g)
    # endt = time()

    # println("My function: $(length(cover)) cliques, with $(endt-start) seconds")

    # start = time()
    # cover = my_clique_edge_cover2([i for i=1:g.n],g)
    # endt = time()
    
    # return 0

    #fim minhas mudanças pra teste

    fsol = open("SOLUTIONS.txt", "a")


    if pm.option == "PURE"
        (aux, auxy) = repFormulation(g)
        mdl = aux
        y = auxy
    elseif pm.option == "PUREN"
        (aux, auxy) = repFormulation(g)
        set_optimizer_attribute(aux, "NodeLimit", 1)
        mdl = aux
        y = auxy
    elseif pm.option == "ASS"
        order = maxDegreeOrdering(g)
        (aux, auxy) = arepFormulation(g, order)
        mdl = aux
        y = auxy
    elseif pm.option == "ASSMIN"
        order = minDegreeOrdering(g)
        (aux, auxy) = arepFormulation(g, order)
        mdl = aux
        y = auxy
    elseif pm.option == "ASSDMAX"
        order = maxDynamicDegreeOrdering(g)
        (aux, auxy) = arepFormulation(g, order)
        mdl = aux
        y = auxy
    elseif pm.option == "ASSN"
        order = maxDegreeOrdering(g)
        (aux, auxy) = arepFormulation(g, order)
        set_optimizer_attribute(aux, "NodeLimit", 1)
        mdl = aux
        y = auxy
    elseif pm.option == "STDN"
        (aux, auxy) = STDFormulation(g)
        set_optimizer_attribute(aux, "NodeLimit", 1)
        mdl = aux
        y = auxy

    elseif pm.option == "CSEQ"
        order = clique_ordering(g, max_clique)
        (aux, auxy) = arepFormulation(g, order)
        mdl = aux
        y = auxy
    elseif pm.option == "ONECMAX"
        order = maxDegreeOrdering(g)
        order = one_clique_ordering(g, order, max_clique)
        (aux, auxy) = arepFormulation(g, order)
        mdl = aux
        y = auxy
    elseif pm.option == "ONECDMAX"
        order = maxDynamicDegreeOrdering(g)
        order = one_clique_ordering(g, order, max_clique)
        (aux, auxy) = arepFormulation(g, order)
        mdl = aux
        y = auxy

    elseif pm.option == "GCSEQ"
        order = clique_ordering(g, max_clique_greedy)

        (aux, auxy) = arepFormulation(g, order)
        mdl = aux
        y = auxy
    elseif pm.option == "ONEGCMAX"
        order = maxDegreeOrdering(g)
        order = one_clique_ordering(g, order, max_clique_greedy)
        (aux, auxy) = arepFormulation(g, order)
        mdl = aux
        y = auxy
    elseif pm.option == "ONEGCDMAX"
        order = maxDynamicDegreeOrdering(g)
        order = one_clique_ordering(g, order, max_clique_greedy)
        (aux, auxy) = arepFormulation(g, order)
        mdl = aux
        y = auxy
    
    else
        println("ERRO OPÇÂO INVALIDA!")
        exit(1)
        (aux, auxy) = STDFormulation(g)
        mdl = aux
        y = auxy
    end

    #open("model.lp", "w") do f
    #    print(f, mdl)
    #end

    set_optimizer_attribute(mdl, "MemLimit", 6.4)
    set_optimizer_attribute(mdl, "TimeLimit", 600)
    set_optimizer_attribute(mdl, "Threads", 12)

    optimize!(mdl)
    ret_value = 0

    status = termination_status(mdl)
    if status==MEMORY_LIMIT
        println("Memory limit!")

        write(fout, pm.filein)

        solvertime = solve_time(mdl)
        println("Solver time = ",solvertime)
        write(fout, ";-;-;-;-;memlimit\n")
        
        close(fout)

        return 0
    end

    #solution_summary(mdl)
    
    #if is_solved_and_feasible(mdl)

		if pm.option == "PURE"
		    ret_value = REPval(y, g, g.n)
		elseif pm.option == "STD"
		    ret_value = STDval(y, g, g.n)
		else
            # if pm.option == "ASS" || pm.option == "ASSMIN" || pm.option == "ASSDMAX"
		    ret_value = AREPval(y, g, g.n, order)    
		# else
		    # println("OK")
		end

		bestsol = objective_value(mdl)
		println("bestsol = ", bestsol)
		gap = relative_gap(mdl)
		bestbound = objective_bound(mdl)
		println("bestbound = ", bestbound)
		solvernodes = node_count(mdl)
		println("Nodes = ", solvernodes)
		solvertime = solve_time(mdl)
		println("Solver time = ",solvertime)
        
        if status==TIME_LIMIT
            solvertime = "timeout"
        end

		write(fout, pm.filein)
		write(fout, ";$bestsol;$bestbound;$gap;$solvernodes;$solvertime\n")
		close(fout)
		return ret_value
		
	#else
	#	write(fout, pm.filein)
	#	write(fout, ";-2;-2;-2;-2;-2\n")
	#	close(fout)
	#end
	return 0
end
