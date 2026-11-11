include("set.jl")

mutable struct myGraph
    n::Integer
    m::Integer
    edges::Array{myBitSet}

    function myGraph(x,y)
        vec = [myBitSet(x) for i = 1:x]
        return new(x,y, vec)
    end
end

function readGraph(f)
    g = myGraph(0,0)
    for l in eachline(f)
        q = split(l, " ")
        a = q[1]

        if a == "p"
            n = parse(Int64, q[3])
            g = myGraph(n,0)

        elseif a == "e"
            addEdge(g, parse(Int64, q[2]), parse(Int64, q[3]))
        end
    end
    return g
end

function addEdge(g::myGraph, v::Integer, u::Integer)
    if (!hasEdge(g,v,u))
        g.m += 1
    end
    add(g.edges[v], u)
    add(g.edges[u], v)
end

function removeEdge(g::myGraph, v::Integer, u::Integer)
    remove(g.edges[v], u)
    remove(g.edges[u], v)
end

function hasEdge(g::myGraph, v::Integer, u::Integer)
    return isIn(g.edges[v], u)
end

function degree(g::myGraph, v::Integer)
    return countBits(g.edges[v])
end

# Maximum degree of a vertex

function Delta(g::myGraph)
    max = countBits(g.edges[1])
    for v = 1:g.n
    	dg = countBits(g.edges[v])
    	if max < dg
    		max = dg
    	end
    end
    return max
end

# Minimum degree of a vertex

function delta(g::myGraph)
    min = countBits(g.edges[1])
    for v = 1:g.n
    	dg = countBits(g.edges[1])
    	if min < dg
    		min = dg
    	end
    end
    return min
end

# Returns the vector of adjacense of vertex v

function getNeig(g::myGraph, v::Integer)
    p = myBitSet(g.n)
    myCopy(g.edges[v], p)
    p.elems[v] = false
    return p
end

# Returns a list of vertices that are neighbors of vertex v

function getNeigList(g::myGraph, v::Integer)
    p = []
    for u = 1:g.n
        if hasEdge(g, v, u) && v!=u
            push!(p, u)
        end
    end
    return p
end

# Return a vector of bool such that p[i] is 1 iff i is not neighbor of v and it is not v

function getAnti(g::myGraph, v::Integer)
    p = myBitSet(g.n)
    compl(g.edges[v], p)
    p.elems[v] = false
    return p
end

# List of vertices that are not v and neither adjacents of v

function getAntiList(g::myGraph, v::Integer)
    p = []
    for u = 1:g.n
        if !hasEdge(g, v, u) && (u!=v)
            push!(p, u)
        end
    end
    return p
end

# Vector of vertices that are not v and neither adjacents of v

function getAntiListPlus(g::myGraph, v::Integer, ordering::Vector{Int})
    p = []
    for u = 1:g.n
        if !hasEdge(g, v, u) && (ordering[v]<ordering[u])
            push!(p, u)
        end
    end
    return p
end

# List of vertices that are not v and not adjacents of v and are greater than v in the ordering

function getAntiPlus(g::myGraph, v::Integer, ordering::Vector{Int64})
    p = myBitSet(g.n)
    for u = 1:g.n
        p.elems[u] = false
        if !hasEdge(g, v, u) && (ordering[v] < ordering[u])
            p.elems[u] = true
        end
    end
    p.elems[v] = false
    return p
end

# List of vertices that are not v and not adjacents of v and are smaller than v in the ordering

function getAntiMinus(g::myGraph, v::Integer, ordering::Vector{Int64})
    p = myBitSet(g.n)
    for u = 1:g.n
        p.elems[u] = false
        if !hasEdge(g, u, v) && (ordering[u] < ordering[v])
            p.elems[u] = true
        end
    end
    return p
end

# List of vertices that are not adjacents of v and are smaller or equal than v in the ordering

function getAntiMinusEq(g::myGraph, v::Integer, ordering::Vector{Int64})
    p = myBitSet(g.n)
    for u = 1:g.n
        p.elems[u] = false
        if !hasEdge(g, u, v) && (ordering[u] <= ordering[v])
            p.elems[u] = true
        end
    end
    return p
end

function printGraph(g::myGraph)
    println("Grafo com |V(G)|= $(g.n) and |E| = $(g.m)")
    for i = 1:g.n
        print("N(", i, ") = ")
        printSet(g.edges[i])
    end
end

# Returns the graph that that contains an edge uv iff u and v have a distance <= 2 in g

function N2(g::myGraph)
    h = myGraph(g.n, 0)

    for i = 1:g.n
        for j = 1:g.n
            if hasEdge(g, i, j)
                addEdge(h, i, j)
            end
            for k = 1:g.n
                if hasEdge(g, i, j) & hasEdge(g, j, k) & (i != j) & (j != k) & (i != k)
                    addEdge(h, i, k)
                end
            end
        end
    end
    return h
end


