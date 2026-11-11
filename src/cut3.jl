include("graph.jl")
include("model.jl")
include("params.jl")
include("set.jl")
include("tools.jl")

using JuMP
using Gurobi

# this function creates the callback function, and optimize the model with it

function verify_sol(g,h,ordering,candidates,color,is_representative)
    x = Dict()
    cliquesH = [clique_edge_cover_max_min_heuristic(toList(getAntiPlus(h, v, ordering)), h) for v=1:g.n] 
	cliquesG = clique_edge_cover_max_min_heuristic([i for i=1:g.n], g)

    for i in 1:g.n
        for neig in candidates[i]
            x[(neig,i)] = 0
        end
    end

    for v in 1:g.n
        if is_representative[v]
            for j in 1:g.n
                if color[v]==color[j]
                    x[(v,j)] = 1
                end
            end
        end
    end

    for v in 1:h.n
        for u in toList(getAntiPlus(h, v, ordering))
            @assert x[v,u] <=  x[v,v]
        end
        for cl in cliquesH[v]
        	@assert (sum(x[v, u] for u in cl) <= x[v,v])
        end
    end

    for v in 1:g.n
		for u in 1:g.n
			lst = intersect(getNeigList(g, v), toList(getAntiPlus(h, u, ordering)))
			if !isempty(lst)
				@assert sum(x[u, w] for w in lst) <= x[u,u]
            end
        end
    end

    #edge restriction for diferent vertices
    for xl in cliquesG
        for yl in cliquesG
        	if (isempty(intersect(xl, yl)))
            	for v in 1:g.n
            	    for u in (v+1):g.n
            	    	xlv = intersect(xl, union(toList(getAntiPlus(h, v, ordering)), [v]) )
            	    	ylv = intersect(yl, union(toList(getAntiPlus(h, v, ordering)), [v]) )
            	    	xlu = intersect(xl, union(toList(getAntiPlus(h, u, ordering)), [u]) )
            	    	ylu = intersect(yl, union(toList(getAntiPlus(h, u, ordering)), [u]) )
            	    	
                        if ((!isempty(xlv) || !isempty(ylv) ) && (!isempty(xlu) || !isempty(ylu) ) )
                            soma = 0
                            for z in xlv
                                soma += x[v,z]
                            end
                            for z in ylv
                                soma += x[v,z]
                            end
                            for z in xlu
                                soma += x[u,z]
                            end
                            for z in ylu
                                soma += x[u,z]
                            end

         	                @assert (soma <= 1 + x[u,u] + x[v,v])
            	        end    
                    end
                end
            end
        end
    end
end

function optimizeWithCut3(
    g::myGraph,
    mdl::Model,
    pm::Dict{String, Any},
    ordering::Vector{Int},
    x::JuMP.Containers.SparseAxisArray{VariableRef, 2, Tuple{Int64, Int64}}
)
    g2 = N2(g)
    candidates = [toList(getAntiMinusEq(g2,v,ordering)) for v in 1:g.n]
    neighbors = [getNeigList(g,v) for v in 1:g.n]
    neighbors2 = [getNeigList(g2,v) for v in 1:g.n]

    reverse_order = []
    id = 0
    while length(reverse_order)!=g.n
        for v in 1:g.n
            if ordering[v]==id
                push!(reverse_order,v)
            end
        end

        id+=1
    end

    number_cuts = 0

    function HeuristicCalback(cb_data)
        x_copy = callback_value.(Ref(cb_data), x)
        
        representatives_vertices = [false for i in 1:g.n]
        color::Vector{Int} = [-1 for i in 1:g.n]
        edges_colors::Set = Set()
        next_color = 0

        for i in 1:g.n
            v = reverse_order[i]

            representative = -1
            for candidate in candidates[v]
                if isOne(x_copy[candidate,v])
                    representative = candidate
                    # @assert ordering[candidate]<=ordering[v]
                    break
                end
            end

            if representative!=-1
                if representative==v
                    color[v] = next_color
                    representatives_vertices[v] = true
                    next_color += 1
                else
                    color[v] = color[representative]
                end


                for neig in neighbors[v]
                    if color[neig]!=-1
                        mi = min(color[v],color[neig])
                        ma = max(color[v],color[neig])
                        # @assert !((mi,ma) in edges_colors)
                        # @assert mi!=ma
                        push!(edges_colors,(mi,ma))
                    end
                end
            end
        end

        for i in 1:g.n
            v = reverse_order[i]

            if color[v]!=-1 continue end

            representative = -1
            for candidate in candidates[v]
                if candidate==v || color[candidate]==-1 || isZero(x_copy[candidate,v])
                    continue
                end
                
                skip = false
                for neig in neighbors2[v]
                    if color[neig] == color[candidate]
                        skip = true
                        break
                    end

                    if color[neig]!=-1
                        mi = min(color[candidate],color[neig])
                        ma = max(color[candidate],color[neig])
                        if (mi,ma) in edges_colors
                            skip = true
                            break
                        end
                    end
                end

                if skip continue end

                representative = candidate
                break
            end

            if representative==-1
                color[v] = next_color
                representatives_vertices[v] = true
                next_color += 1
            else
                color[v] = color[representative]
            end

            for neig in neighbors[v]
                if color[neig]!=-1
                    mi = min(color[v],color[neig])
                    ma = max(color[v],color[neig])
                    # @assert !((mi,ma) in edges_colors)
                    push!(edges_colors,(mi,ma))
                end
            end
        end

        vars_list = VariableRef[]
        vals_list = Float64[]
        for v in 1:g.n
            for candidate in candidates[v]
                push!(vars_list,x[candidate,v])

                if representatives_vertices[candidate] &&
                    color[candidate]==color[v]
                    push!(vals_list,1)
                else
                    push!(vals_list,0)
                end
            end
        end

        status = MOI.submit(
            mdl, 
            MOI.HeuristicSolution(cb_data), 
            vars_list,
            vals_list
        )

        # val_obj_candidata = sum(representatives_vertices[v] for v in 1:g.n)
        # if has_values(mdl)
        #     incumbent_atual = objective_value(mdl)
            
        #     # Para problemas de MINIMIZAÇÃO:
        #     if val_obj_candidata >= incumbent_atual
        #         println("A solução seria rejeitada por objetivo: ela é pior ou igual ao incumbent ($val_obj_candidata >= $incumbent_atual).")
        #     else
        #         println("A solucao melhoraria, talvez esteja inviavel????")
        #         exit(31)
        #     end
        # end
        # verify_sol(g,g2,ordering,candidates,color,representatives_vertices)

        # if status == MOI.HEURISTIC_SOLUTION_ACCEPTED
        #     number_cuts += 1
        #     exit(13)
        # end
    end
    
    set_attribute(mdl, "PreCrush", 1)
    set_attribute(mdl, MOI.HeuristicCallback(), HeuristicCalback)
    
    optimize!(mdl)

    return number_cuts

end