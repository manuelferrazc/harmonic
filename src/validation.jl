include("graph.jl")

function isOne(x)
    return abs(x-1)<1e-6
end
    
function maxDegreeOrdering(g::myGraph)
    order = [0 for v=1:g.n]
    vert = [v for v=1:g.n]
    deg = [degree(g, v) for v=1:g.n]

    for i = 1:g.n
        for j = 2:g.n
            if deg[j-1] < deg[j]
                aux = deg[j-1]
                deg[j-1] = deg[j]
                deg[j] = aux
                aux = vert[j-1]
                vert[j-1] = vert[j]
                vert[j] = aux
            end
        end
    end

    for i = 1:g.n
        order[vert[i]] = i
    end

    return order
end


function minDegreeOrdering(g::myGraph)
    order = [0 for i=1:g.n]
    deg = [degree(g,v) for v=1:g.n]

    cnt = 1

    for i=0:g.n
        for v=1:g.n
            if deg[v]==i
                order[v] = cnt
                cnt+=1
            end
        end
    end

    return order
end


function maxDynamicDegreeOrdering(g::myGraph)
    deg = [degree(g,v) for v=1:g.n]
    del = [false for v=1:g.n]

    order = [0 for i=1:g.n]
    cnt = 1

    for i=1:g.n
        next = -1
        max = -1

        for v=1:g.n
            if del[v]==false && deg[v]>max
                max = deg[v]
                next = v
            end
        end

        for u=getNeigList(g,next)
            deg[u]-=1
        end

        order[next] = cnt
        cnt+=1

        del[next] = true
    end

    return order
end

function clique_ordering(g::myGraph, get_clique::F) where {F}
    ordering::Vector{Int64} = [0 for i in 1:g.n]

    sub = [i for i in 1:g.n]
    h = N2(g)
    cliques = []

    while length(sub)>0
        cl = get_clique(h,sub)
        push!(cliques,cl)
        
        for i in cl
            ordering[i] = length(cliques)
        end

        setdiff!(sub,cl)
    end

    # println("ordering: $ordering")

    return ordering
end

function one_clique_ordering(g::myGraph, ordering::Vector{Int}, get_clique::F, DMAX::Bool = false) where {F}
    h = N2(g)

    for i = 1:g.n
        ordering[i] += 1
    end

    C = get_clique(h,[i for i = 1:g.n])
    for i in C
        ordering[i] = 1
    end

    if !DMAX 
        return ordering
    end

    deg = [degree(g,v) for v=1:g.n]
    del = [false for v=1:g.n]

    for i in C
        del[i] = true
        for j in getNeigList(g,i)
            deg[j]-=1
        end
    end

    cnt = 2

    for i=1:g.n
        next = -1
        max = -1

        for v=1:g.n
            if del[v]==false && deg[v]>max
                max = deg[v]
                next = v
            end
        end

        if next==-1 break end

        for u=getNeigList(g,next)
            deg[u]-=1
        end

        ordering[next] = cnt
        cnt+=1

        del[next] = true
    end

    return ordering
end

function reorder(A::Vector{Integer}, B::Vector{Integer}, n::Integer)
    aux = 0
    for i = 2:n
    	if B[A[i-1]] > B[A[i]]
            aux = A[i-1]
            A[i-1] = A[i]
            A[i] = aux
        end
    end
end

function REPval( y, g, n)
    x = value.(y)
    h = N2(g)
    pairs = [false for i=1:n, j=1:n]
    colors = [-1 for i = 1:n]
    cor = 1;

    for v in 1:n
        if x[v,v] == 1
            colors[v] = cor
            cor = cor + 1
        end
    end

    for v in 1:n
        for u in 1:n
            if !hasEdge(h,v,u) && u!= v
                if x[v,u] == 1 && colors[u] == -1
                    colors[u] = colors[v]
                end
            end
        end
    end

    println("COLORING")
    for v in 1:n
        println("$v has color $(colors[v])")
    end

    for v in 1:n
        for u in (v+1):n
            if hasEdge(g,v,u)
                if pairs[colors[v],colors[u]]
                    println("PROBLEMS WITH VERTICES $v AND $u")
                    return 1
                end
                pairs[colors[v],colors[u]] = true
            end
        end
    end
	return 0
end

function AREPval( y, g, n, order)
    x = value.(y)
    h = N2(g)
    pairs = [false for i=1:n, j=1:n]
    colors = [-1 for i = 1:n]
    cor = 1;

    for v in 1:n
        if isOne(x[v,v])
            colors[v] = cor
            cor = cor + 1
        end
    end

    for v in 1:n
        for u in 1:n
            if !hasEdge(h,v,u) && u!= v && (order[v] <= order[u])
                if isOne(x[v,u]) && colors[u] == -1
                    colors[u] = colors[v]
                end
            end
        end
    end

    println("COLORING")
    for v in 1:n
        println("$v has color $(colors[v])")
    end

    for v in 1:n
        for u in (v+1):n
            if hasEdge(g,v,u)
                if pairs[colors[v],colors[u]]
                    println("PROBLEMS WITH VERTICES $v AND $u")
                    return 1
                end
                pairs[colors[v],colors[u]] = true
            end
        end
    end
	return 0
end


function STDval(y, g, n)
    x = value.(y)
    c = Int( min(ceil(2*Delta(g)*sqrt(g.n-1)) ,  g.n)) 

    pairs = [false for i=1:c, j=1:c]
    colors = [-1 for i = 1:n]


    for v in 1:n
        for i in 1:c
            if x[v,i] == 1 && colors[v] == -1
                colors[v] = i
            end
        end
    end


    println("COLORING")
    for v in 1:n
        println("$v has color $(colors[v])")
    end

    for v in 1:n
        for u in (v+1):n
            if hasEdge(g,v,u)
                if pairs[colors[v],colors[u]]
                    println("PROBLEMS WITH COLORS $(colors[v]) AND $(colors[u])")
					return 1
                end
                pairs[colors[v],colors[u]] = true
                pairs[colors[u],colors[v]] = true
            end
        end
    end
    
    return 0
end
