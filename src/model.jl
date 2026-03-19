include("graph.jl")
include("tools.jl")

using JuMP
using Gurobi
using DataStructures

function STDFormulation(g::myGraph)
    cliques = clique_edge_cover([i for i=1:g.n], g)
    md = Model(Gurobi.Optimizer)
    c = Int( min( ceil(2*Delta(g)*sqrt(g.n-1)),  g.n ) ) 		

    #variables
    @variable(md, x[i=1:g.n, j=1:c] , Bin)
    @variable(md, w[i=1:c] , Bin)

    #removing simetries
    for i in 2:c
        con = @constraint(md, w[i] <= w[i-1])
        set_name(con, "ASSIMETRIC V=$i ")
    end

    #all vertices must have a color
    for v in 1:g.n
        lst = [u for u in 1:c]
        con = @constraint(md, sum(x[v, y] for y in lst) == 1)
        set_name(con, "MUST HAVE A COLOR V=$v ")
        for i in lst
            con = @constraint(md, x[v, i] <= w[i])
            set_name(con, "USED COLOR FOR V=$v and COLOR=$i")
        end
    end

    #edges must have different colors
    for cl in cliques
  		for k in 1:c
        	con = @constraint(md, sum(x[y, k] for y in cl)<= w[k])
            set_name(con, "EDGE CONST CLIQUE=$cl and COLOR=$k ")
        end
    end

    #all vertices in the neig for a fixed vertex must have different colors	
    for v in 1:g.n
		for k in 1:c
			con = @constraint(md, sum(x[w, k] for w in getNeigList(g, v)) <= w[k])
            set_name(con, "HARMONIC SIMPLE V=$v COLOR k=$k")
        end
    end


    for xl in cliques
        for yl in cliques
            for k in 1:c
                for j in (k+1):c
                    if (isempty(intersect(xl, yl)))
                        con = @constraint(md, sum(x[u, k] for u in xl)
                        + sum(x[v, k] for v in yl) + sum(x[u, j] for u in xl)
                        + sum(x[v, j] for v in yl) <= 1 + w[j] + w[k])
                        set_name(con, "HARMONIC COMPOST CL1=$xl CL2=$yl COLORS k=$k and j=$j ")
                    end
                end
            end
        end
    end

    @objective(md, Min, sum(w[i] for i = 1:c))

    return (md, x)

end

function repFormulation(g::myGraph)
    md =  Model(Gurobi.Optimizer)
    h = N2(g)
	cliquesH = [clique_edge_cover(toList(getAnti(h, v)), h) for v=1:g.n] 
	cliquesG = clique_edge_cover([i for i=1:g.n], g)
	
    #variables
    @variable(md, x[i=1:g.n, j=1:g.n; !hasEdge(h, i, j) ] , Bin)

    #representative constraint
    for v in 1:h.n
        lst = [u for u in 1:g.n if (!hasEdge(h, u, v))]
        con = @constraint(md, sum(x[y, v] for y in lst) == 1)
        set_name(con, "REP CONST V=$v ")
    end


    #stable set constraints
    for v in 1:h.n
        for u in toList(getAnti(h, v))
            con = @constraint(md, x[v,u] <=  x[v,v])
            set_name(con, "SINGLE CONST V=$v U=$u")
        end
        for cl in cliquesH[v]
        	con = @constraint(md,  sum(x[v, u] for u in cl) <= x[v,v])
            set_name(con, "EDGE CONST Clique=$cl and V=$v")
        end
    end

    for v in 1:g.n
		for u in 1:g.n
			lst = intersect(getNeigList(g, v), toList(getAnti(h, u)))
			if !isempty(lst)
				con = @constraint(md, sum(x[u, w] for w in lst) <= x[u,u])
            	set_name(con, "HARMONIC SIMPLE V=$v COLOR U=$u")
            end
        end
    end

    #edge restriction for diferent vertices
    for xl in cliquesG
        for yl in cliquesG
        	if (isempty(intersect(xl, yl)))
            	for v in 1:g.n
            	    for u in (v+1):g.n
            	    	xlv = intersect(xl, union(toList(getAnti(h, v)), [v]) )
            	    	ylv = intersect(yl, union(toList(getAnti(h, v)), [v]) )
            	    	xlu = intersect(xl, union(toList(getAnti(h, u)), [u]) )
            	    	ylu = intersect(yl, union(toList(getAnti(h, u)), [u]) )
            	    	if ((!isempty(xlv) || !isempty(ylv) ) && (!isempty(xlu) || !isempty(ylu) ) )
         	               con = @constraint(md, sum(x[v, z] for z in xlv)
            	            + sum(x[v, z] for z in ylv) + sum(x[u, z] for z in xlu)
            	            + sum(x[u, z] for z in ylu) <= 1 + x[u,u] + x[v,v])
            	            set_name(con, "HARMONIC COMPOST CL1=$xl CL2=$yl VERTICES V=$v and U=$u ")
            	        end    
                    end
                end
            end
        end
    end    
    

    #objective function
    @objective(md, Min, sum(x[v, v] for v = 1:g.n))

    return (md, x)
end


function arepFormulation(g::myGraph, ordering::Vector{Int64}, rel::Bool = false)
    md =  Model(Gurobi.Optimizer)
    h = N2(g)
	cliquesH = [clique_edge_cover(toList(getAntiPlus(h, v, ordering)), h) for v=1:g.n] 
	cliquesG = clique_edge_cover([i for i=1:g.n], g)
	
    #variables
    if rel
        @variable(md, 0 <= x[i=1:g.n, j=1:g.n; !hasEdge(h, i, j) && (ordering[i] <= ordering[j]) ] <= 1)
    else
        @variable(md, x[i=1:g.n, j=1:g.n; !hasEdge(h, i, j) && (ordering[i] <= ordering[j]) ], Bin)
    end


    #representative constraint
    for v in 1:h.n
        lst = [u for u in 1:g.n if (!hasEdge(h, u, v) && (ordering[u] <= ordering[v]))]
        con = @constraint(md, sum(x[y, v] for y in lst) == 1)
        set_name(con, "REP CONST V=$v ")
    end


    #stable set constraints
    for v in 1:h.n
        for u in toList(getAntiPlus(h, v, ordering))
            con = @constraint(md, x[v,u] <=  x[v,v])
            set_name(con, "SINGLE CONST V=$v U=$u")
        end
        for cl in cliquesH[v]
        	con = @constraint(md,  sum(x[v, u] for u in cl) <= x[v,v])
            set_name(con, "EDGE CONST Clique=$cl and V=$v")
        end
    end

    for v in 1:g.n
		for u in 1:g.n
			lst = intersect(getNeigList(g, v), toList(getAntiPlus(h, u, ordering)))
			if !isempty(lst)
				con = @constraint(md, sum(x[u, w] for w in lst) <= x[u,u])
            	set_name(con, "HARMONIC SIMPLE V=$v COLOR U=$u")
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
         	               con = @constraint(md, sum(x[v, z] for z in xlv)
            	            + sum(x[v, z] for z in ylv) + sum(x[u, z] for z in xlu)
            	            + sum(x[u, z] for z in ylu) <= 1 + x[u,u] + x[v,v])
            	            set_name(con, "HARMONIC COMPOST CL1=$xl CL2=$yl VERTICES V=$v and U=$u ")
            	        end    
                    end
                end
            end
        end
    end    
    

    #objective function
    @objective(md, Min, sum(x[v, v] for v = 1:g.n))

    return (md, x)

end


# function cliqueSeqFormulation(g::myGraph, get_clique::F) where {F}
#     ordering::Vector{Int64} = [0 for i in 1:g.n]

#     cliques = []
#     sub = [i for i in 1:g.n]
#     h = N2(g)

#     while length(sub)>0
#         cl = get_clique(h,sub)
#         push!(cliques,cl)
        
#         for i in cl
#             ordering[i] = length(cliques)
#         end

#         setdiff!(sub,cl)
#     end

#     md =  Model(Gurobi.Optimizer)
# 	cliquesH = [clique_edge_cover(toList(getAntiPlus(h, v, ordering)), h) for v=1:g.n] 
# 	cliquesG = clique_edge_cover([i for i=1:g.n], g)
	
#     #variables
#     @variable(md, x[i=1:g.n, j=1:g.n; !hasEdge(h, i, j) && ordering[i] <= ordering[j] ] , Bin)

#     #representative constraint
#     for v in 1:h.n
#         lst = [u for u in 1:g.n if (!hasEdge(h, u, v) && ordering[u] <= ordering[v])]
#         con = @constraint(md, sum(x[y, v] for y in lst) == 1)
#         set_name(con, "REP CONST V=$v ")
#     end


#     #stable set constraints
#     for v in 1:h.n
#         for u in toList(getAntiPlus(h, v, ordering))
#             con = @constraint(md, x[v,u] <=  x[v,v])
#             set_name(con, "SINGLE CONST V=$v U=$u")
#         end
#         for cl in cliquesH[v]
#         	con = @constraint(md,  sum(x[v, u] for u in cl) <= x[v,v])
#             set_name(con, "EDGE CONST Clique=$cl and V=$v")
#         end
#     end

#     for v in 1:g.n
# 		for u in 1:g.n
# 			lst = intersect(getNeigList(g, v), toList(getAntiPlus(h, u, ordering)))
# 			if !isempty(lst)
# 				con = @constraint(md, sum(x[u, w] for w in lst) <= x[u,u])
#             	set_name(con, "HARMONIC SIMPLE V=$v COLOR U=$u")
#             end
#         end
#     end

#     #edge restriction for diferent vertices
#     for xl in cliquesG
#         for yl in cliquesG
#         	if (isempty(intersect(xl, yl)))
#             	for v in 1:g.n
#             	    for u in (v+1):g.n
#             	    	xlv = intersect(xl, union(toList(getAntiPlus(h, v, ordering)), [v]) )
#             	    	ylv = intersect(yl, union(toList(getAntiPlus(h, v, ordering)), [v]) )
#             	    	xlu = intersect(xl, union(toList(getAntiPlus(h, u, ordering)), [u]) )
#             	    	ylu = intersect(yl, union(toList(getAntiPlus(h, u, ordering)), [u]) )
#             	    	if ((!isempty(xlv) || !isempty(ylv) ) && (!isempty(xlu) || !isempty(ylu) ) )
#          	               con = @constraint(md, sum(x[v, z] for z in xlv)
#             	            + sum(x[v, z] for z in ylv) + sum(x[u, z] for z in xlu)
#             	            + sum(x[u, z] for z in ylu) <= 1 + x[u,u] + x[v,v])
#             	            set_name(con, "HARMONIC COMPOST CL1=$xl CL2=$yl VERTICES V=$v and U=$u ")
#             	        end    
#                     end
#                 end
#             end
#         end
#     end    
    

#     #objective function
#     @objective(md, Min, sum(x[v, v] for v = 1:g.n))

#     return (md, x)

# end

# function oneCliqueFormulation(g::myGraph, ordering::Vector{Int64}, get_clique::F) where {F}
#     md =  Model(Gurobi.Optimizer)
#     h = N2(g)
    
#     for i = 1:g.n
#         ordering[i] += 1
#     end
    
#     for i in get_clique(h,[i for i = 1:g.n])
#         ordering[i] = 1
#     end

#     cliquesH = [clique_edge_cover(toList(getAntiPlus(h, v, ordering)), h) for v=1:g.n] 
#     cliquesG = clique_edge_cover([i for i=1:g.n], g)

#     #variables
#     @variable(md, x[i=1:g.n, j=1:g.n; !hasEdge(h, i, j) && (ordering[i] <= ordering[j]) ] , Bin)

#     #representative constraint
#     for v in 1:h.n
#         lst = [u for u in 1:g.n if (!hasEdge(h, u, v) && (ordering[u] <= ordering[v]))]
#         con = @constraint(md, sum(x[y, v] for y in lst) == 1)
#         set_name(con, "REP CONST V=$v ")
#     end


#     #stable set constraints
#     for v in 1:h.n
#         for u in toList(getAntiPlus(h, v, ordering))
#             con = @constraint(md, x[v,u] <=  x[v,v])
#             set_name(con, "SINGLE CONST V=$v U=$u")
#         end
#         for cl in cliquesH[v]
#         	con = @constraint(md,  sum(x[v, u] for u in cl) <= x[v,v])
#             set_name(con, "EDGE CONST Clique=$cl and V=$v")
#         end
#     end

#     for v in 1:g.n
# 		for u in 1:g.n
# 			lst = intersect(getNeigList(g, v), toList(getAntiPlus(h, u, ordering)))
# 			if !isempty(lst)
# 				con = @constraint(md, sum(x[u, w] for w in lst) <= x[u,u])
#             	set_name(con, "HARMONIC SIMPLE V=$v COLOR U=$u")
#             end
#         end
#     end

#     #edge restriction for diferent vertices
#     for xl in cliquesG
#         for yl in cliquesG
#         	if (isempty(intersect(xl, yl)))
#             	for v in 1:g.n
#             	    for u in (v+1):g.n
#             	    	xlv = intersect(xl, union(toList(getAntiPlus(h, v, ordering)), [v]) )
#             	    	ylv = intersect(yl, union(toList(getAntiPlus(h, v, ordering)), [v]) )
#             	    	xlu = intersect(xl, union(toList(getAntiPlus(h, u, ordering)), [u]) )
#             	    	ylu = intersect(yl, union(toList(getAntiPlus(h, u, ordering)), [u]) )
#             	    	if ((!isempty(xlv) || !isempty(ylv) ) && (!isempty(xlu) || !isempty(ylu) ) )
#          	               con = @constraint(md, sum(x[v, z] for z in xlv)
#             	            + sum(x[v, z] for z in ylv) + sum(x[u, z] for z in xlu)
#             	            + sum(x[u, z] for z in ylu) <= 1 + x[u,u] + x[v,v])
#             	            set_name(con, "HARMONIC COMPOST CL1=$xl CL2=$yl VERTICES V=$v and U=$u ")
#             	        end    
#                     end
#                 end
#             end
#         end
#     end    
    

#     #objective function
#     @objective(md, Min, sum(x[v, v] for v = 1:g.n))

#     return (md, x)

# end