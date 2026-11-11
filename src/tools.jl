include("graph.jl")
include("set.jl")

using DataStructures
using Gurobi
using JuMP


function isOne(x)
    return abs(x-1)<1e-6
end

function isZero(x)
	return abs(x)<1e-6
end


# Edges of the induced subgraph of the vertices in S

function build_aux_edge_list(S::Vector{Int64}, G::myGraph)

	E_list = []	
	for v in S
		for u in S
			if u < v && hasEdge(G,u,v)
				push!(E_list, (u,v))
			end
		end 
	end
	return E_list
end
	
# Edges of the induced subgraph of the vertices in S (but as a matrix)

function build_aux_edge_matrix(S::Vector{Int64}, G::myGraph)
	E_s = [[false for v = 1:G.n] for u = 1:G.n]	
	for v in S
		for u in S
			if u < v && hasEdge(G,u,v)
				E_s[v][u] = true
				E_s[u][v] = true
			end
		end 
	end
	return E_s
end

function neig_in_S(v::Int64, S::Vector{Int64}, E_s)
	Nv = []
	for s in S
		if E_s[v][s]
			push!(Nv, s)
		end
	end
	return Nv
end

function expand_clique(cl::Vector{Int64}, G::myGraph, S::Vector{Int64})
	Nc = []
	for v in S
		if !(v in cl)
			push!(Nc, v)		
		end
	end
	
	for v in cl
		intersect!(Nc, getNeigList(G, v))
	end
	
	while !isempty(Nc)
		u = pop!(Nc)
		push!(cl, u)
		intersect!(Nc, getNeigList(G, u))
	end
	
end

function clique_edge_cover_greedy(S::Vector{Int64}, G::myGraph)
	CC = []
	E_list = build_aux_edge_list(S,G)
	E_s = build_aux_edge_matrix(S,G)
	while !isempty(E_list)
		(v, u) = pop!(E_list)
		C = [v,u]
		E_s[v][u] = false
		E_s[u][v] = false
		
		Nc = neig_in_S(v,S,E_s)
		intersect!(Nc, neig_in_S(u,S,E_s))
		
		while !isempty(Nc)
			w = pop!(Nc)
			for k in C
				if k < w
					deleteat!(E_list, findall(x->x==(k,w),E_list))
				else
					deleteat!(E_list, findall(x->x==(w,k),E_list))
				end
				E_s[k][w] = false
				E_s[w][k] = false
			end
			intersect!(Nc, neig_in_S(w,S,E_s))
			push!(C, w)
		end
		
		push!(CC, C)
	end
	
	for cl in CC
		expand_clique(cl, G, S)
	end
	
	return CC
end



function clique_edge_cover_sequential_heuristic(Subset::Vector{Int64}, G::myGraph) # algorithm 1
	CC = []

	c = [[0 for i=1:G.n] for j=1:G.n] # aresta c[i][j] está coberta (1) ou não (0, valor incial)

	w = [length(intersect(Subset,getNeigList(G,i))) for i=1:G.n] # quantas arestas i tem que não estão cobertas (inicialmente todas)

	for i=Subset
		while w[i]>0
			ck = [i]
			W = intersect(Subset,getNeigList(G,i))
			
			s = [1-c[i][j] for j=1:G.n] # s[i] representa quantas arestas não cobertas saem de i e vão pra clique
			
			while true
				u = 1
				su = -1
				for j=W
					if s[j]>su
						u=j
						su = s[j]
					end
				end
				
				while su>0
					for j=ck
						if c[u][j]==0
							c[u][j] = 1
							c[j][u] = 1
							w[u] -= 1
							w[j] -= 1
						end
					end

					push!(ck,u)
					intersect!(W,getNeigList(G,u))

					for j=W
						if c[u][j]==0
							s[j] += 1
						end
					end
				
					
					u = 1
					su = 0
					for j=W
						if s[j]>su
							u=j
							su = s[j]
						end
					end
				end
				
				u=-1
				v=-1
				su = -1

				for u1=W
					for u2=W
						if u1!=u2 && c[u1][u2]==0 && min(w[u1],w[u2])>su
							u = u1
							v = u2
							su = min(w[u],w[v])
						end
					end
				end
				
				if u==-1 break end
				
				c[u][v] = 1
				c[v][u] = 1
				w[u] -= 1
				w[v] -= 1
				
				push!(ck,u)
				push!(ck,v)
				intersect!(W,getNeigList(G,u))
				intersect!(W,getNeigList(G,v))
				for j=W
					if c[u][j] == 0
						s[j] += 1
					end
					if c[v][j] == 0
						s[j] +=1
					end
				end
			end
			push!(CC,ck)
		end
	end

	return remove_redundant_cliques(G,CC)
	# return CC
end


function clique_edge_cover_max_min_heuristic(Subset::Vector{Int64}, G::myGraph, max_flag::Bool = true) # algorithm 2
	CC = []
	
	# aresta c[i,j] está coberta (1) ou não (0, valor incial)
	c = Dict((i,j) => 0 for i in Subset, j in Subset if i<j && hasEdge(G,i,j))

	# quantas arestas i tem que não estão cobertas (inicialmente todas)
	w = Dict(i => length(intersect(Subset,getNeigList(G,i))) for i in Subset)
	U = Set{Int64}()
	
	for i=Subset
		if w[i]>0 
			push!(U,i)
		end
	end
	
	while length(U)>0
		i::Int64 = pop!(U)
		push!(U,i)
		
		if max_flag
			for u in U
				if w[u]>w[i]
					i = u
				end
			end
		else
			for u=U
				if w[u]<w[i]
					i = u
				end
			end
		end
		
		while w[i]>0
			ck = [i]
			W = intersect(Subset,getNeigList(G,i))

			s = Dict(j => 1 - c[min(i,j),max(i,j)] for j in W)

			function argmaxU() 
				u = -1
				su = -100
				for j=W
					if s[j]>su
						u=j
						su = s[j]
					end
				end
				return u,su
			end
			
			u, su = argmaxU()

			while true
				# println(ck)
				while su>0
					for j=ck
						if u==j
							println("j = $j")
							println("ck = $ck")
							exit()
						end
						if c[min(u,j),max(u,j)]==0
							c[min(u,j),max(u,j)] = 1
							w[u] -= 1
							w[j] -= 1
						end
					end
					push!(ck,u)
					intersect!(W,getNeigList(G,u))

					for j=W
						if c[min(u,j),max(u,j)]==0
							s[j] += 1
						end
					end

					u, su = argmaxU()
				end

				u=-1
				v=-1
				su = -1

				for u1=W
					for u2=W
						if u1<u2 && hasEdge(G,u1,u2) && c[u1,u2]==0 && min(w[u1],w[u2])>su
							u = u1
							v = u2
							su = min(w[u],w[v])
						end
					end
				end
				
				if u!=-1
					c[min(u,v),max(u,v)] = 1
					
					w[u] -= 1
					w[v] -= 1
					
					push!(ck,u)
					push!(ck,v)
					
					intersect!(W,getNeigList(G,u))
					intersect!(W,getNeigList(G,v))
					
					for j=W
						if c[min(u,j),max(u,j)]==0 
							s[j] += 1
						end
						
						if c[min(u,j),max(u,j)] == 0
							s[j] += 1
						end
					end
					
					u, su = argmaxU()
				else
					break
				end
			end
			push!(CC,ck)
		end

		empty!(U)
		
		for i=Subset
			if w[i]>0 
				push!(U,i)
			end
		end
	end

	return remove_redundant_cliques(G,CC)
end


function remove_redundant_cliques(g::myGraph, CC::Vector{Any})
	return CC
	CC2 = []

	qtd = [[0 for i=1:g.n] for j=1:g.n]
	
	for clique=CC
		n::Int64 = length(clique)

		new::Bool = false

		for i=1:n
			for j=(i+1):n
				v::Int64 = clique[i]
				u::Int64 = clique[j]
				
				if qtd[v][u]==0
					new = true
					break
				end
			end
			if new==true break end
		end

		if new
			for i=1:n
				for j=(i+1):n
					v::Int64 = clique[i]
					u::Int64 = clique[j]
					qtd[v][u] = 1
					qtd[u][v] = 1
				end
			end

			push!(CC2,clique)
		end
	end

	return CC2
end

function max_clique(g::myGraph,S::Vector{Int64})
    md = Model(Gurobi.Optimizer)
	set_silent(md)
    n = length(S)
    
    @variable(md,x[1:n],Bin)

    for i=1:n
        for j=(i+1):n
            u = S[i]
            v = S[j]

            if !hasEdge(g,u,v)
                @constraint(md,x[i]+x[j]<=1)
            end
        end
    end

    @objective(md, Max, sum(x[i] for i=1:n))

    optimize!(md)

	CC = []
	for i in 1:n
		if value(x[i])==1
			push!(CC,S[i])
		end
	end

	return CC
end

function max_clique_greedy(g::myGraph, S::Vector{Int64})
    CC = []
        
    while length(S)>0
        d = Dict{Int,Int}(i=>0 for i in S)
        
        for i = 1:length(S)
            for j = (i+1):length(S)
                u = S[i]
                v = S[j]

                if hasEdge(g,u,v)
                    d[u]+=1
                    d[v]+=1
                end
            end
        end

        v = S[1]

        for i in S
            if d[i]>d[v]
                v = i
            end
        end

        push!(CC,v)

        S = intersect(S,getNeigList(g,v))
    end

    return CC
end

function clique_edge_cover_min_heuristic(Subset::Vector{Int64}, G::myGraph)
	return clique_edge_cover_max_min_heuristic(Subset,G,false)
end

function get_clique_edge_cover_function(opt::String)
	if opt == "greedy"
		return clique_edge_cover_greedy
	elseif opt == "seq"
		return clique_edge_cover_sequential_heuristic
	elseif opt == "max"
		return clique_edge_cover_max_min_heuristic
	else
		return clique_edge_cover_min_heuristic
	end
end
