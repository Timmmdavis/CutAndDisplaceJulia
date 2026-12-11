"""
	(P1,P2,P3,Triangles,Points,MidPoint,FaceNormalVector)=CleanEdgeTris(Points,Triangles)

Tidies the crack front (mesh border) so the rim triangles can be made isosceles by IsosceliseEdgeTris.
Repeated until nothing changes:
 1. Broken triangles are removed: a point used twice, the same triangle twice, or a third (fourth...)
    triangle on one edge (the smallest go). Points with identical coordinates are merged.
 2. Triangles hanging off the front are removed: triangles with two or three edges on the front (spikes,
    lone triangles), flat rim triangles whose inner point nearly lies on the front edge (apex angle >165°,
    when that point is not on the front already), rim triangles folded back over the mesh (>120° from
    every neighbour), flaps and fins folded back over the mesh (FoldedFlapTriangles: where advancing front
    over-fills the point cloud and the surface doubles back on itself), and strips one triangle wide
    (cut off along an inner edge joining two front points, when no point on that side is off the front),
    and the tips of sharp spikes of the front (the triangles at a front point spanning <45° are removed).
 2c. Intersections (the BEM cannot have them): a separate piece of mesh crossing another is removed (the one with
    less area); within one piece, of each two crossing triangles the one nearer the front is removed, so the mesh
    is peeled back from the front until nothing crosses (a warning if that has to cut in from inside).
 3. Non-manifold points (a pinched front, where the front touches itself, or two parts of the mesh joined only at
    a point) are fixed by removing, at that point, triangles of the smaller fan(s) around it: the one with the
    most front edges first (the smallest if tied).
 4. Rim triangles sharing an inner point are collapsed into one (CollapseEdgeTris), where that is safe.
Finally every triangle is turned to face the same way as its neighbours (each piece keeping the way most
of its area faced). Triangles are only removed from the front inwards (never from inside, so no holes are
cut), and only replaced by triangles that cover the same area without overlapping anything.
"""
function CleanEdgeTris(Points,Triangles)

#Points and triangles as vectors; identical coordinates are one point
Id=Dict{NTuple{3,Float64},Int}(); X=Vector{Vector{Float64}}()
PointId(p)=get!(Id,(Float64(p[1]),Float64(p[2]),Float64(p[3]))) do; push!(X,Float64.(collect(p))); length(X); end
size(Points,2)==4 && size(Triangles,2)==3 || error("CleanEdgeTris: Points must be n×4 (number, x, y, z) and Triangles n×3")
all(isinteger,Points[:,1]) || error("CleanEdgeTris: Points[:,1] must be the point numbers (Points is n×4: number, x, y, z)")
Row=Dict(Int(Points[i,1])=>i for i=1:size(Points,1))
all(haskey(Row,v) for v in Triangles) || error("CleanEdgeTris: Triangles use point numbers that are not in Points[:,1]")
Bad=[v for v in unique(vec(Triangles)) if !all(isfinite,Points[Row[v],2:4])]
isempty(Bad) || error("CleanEdgeTris: $(length(Bad)) points used by triangles have NaN or Inf coordinates (point numbers $(first(Bad,5))...): the geometry there is unknown, so this is not repaired")
T=[[PointId(Points[Row[Triangles[i,k]],2:4]) for k=1:3] for i=1:size(Triangles,1)]
#points closer than 1e-6 of the typical edge length are one point (exported and re-read meshes, near-duplicates)
let ok=[all(isfinite,x) for x in X], Len=[norm(X[t[k]]-X[t[mod1(k+1,3)]]) for t in T for k=1:3 if ok[t[k]] && ok[t[mod1(k+1,3)]]]
	Len=filter(>(0),Len)
	if !isempty(Len)
		tol=1e-6*sort(Len)[cld(length(Len),2)]
		lo=reduce((a,b)->min.(a,b),X[ok]); G=Dict{NTuple{3,Int},Vector{Int}}(); To=collect(1:length(X))
		for v in findall(ok)
			c=Tuple(floor.(Int,(X[v]-lo)/(10tol)))
			for d in Iterators.product(-1:1,-1:1,-1:1), w in get(G,c.+d,Int[])
				norm(X[v]-X[w])<=tol && (To[v]=To[w]; break)
			end
			To[v]==v && push!(get!(G,c,Int[]),v)
		end
		T=[[To[v] for v in t] for t in T]
	end
end

Nrm(t)=cross(X[t[2]]-X[t[1]],X[t[3]]-X[t[1]])
Area(t)=norm(Nrm(t))/2
Ang(p,q,r)=acosd(clamp(dot(normalize(q-p),normalize(r-p)),-1,1))       #angle at p
Removed=Dict(:broken=>0,:hanging=>0,:pinch=>0,:collapsed=>0,:created=>0)

for round=1:1000
	n0=length(T); changed=false

	#1. Broken triangles
	keep=[length(unique(t))==3 && all(v->all(isfinite,X[v]),t) && Area(t)>0 for t in T]
	seen=Set{Vector{Int}}()
	for (i,t) in enumerate(T); keep[i] || continue; s=sort(t); s in seen ? (keep[i]=false) : push!(seen,s); end
	tris=Dict{Tuple{Int,Int},Vector{Int}}()
	for (i,t) in enumerate(T); keep[i] || continue; for k=1:3; push!(get!(tris,minmax(t[k],t[mod1(k+1,3)]),Int[]),i); end; end
	for (e,L) in tris
		L=filter(i->keep[i],L); length(L)>2 || continue
		for i in L[sortperm(Area.(T[L]),rev=true)][3:end]; keep[i]=false; end
	end
	Removed[:broken]+=count(!,keep); T=T[keep]

	#2. Triangles hanging off the front
	cnt=EdgeCount(T)
	Free(t)=[cnt[minmax(t[k],t[mod1(k+1,3)])]==1 for k=1:3]
	OnFront=Set(v for (e,c) in cnt if c==1 for v in e)
	nb=Dict{Tuple{Int,Int},Vector{Int}}()
	for (i,t) in enumerate(T), k=1:3; push!(get!(nb,minmax(t[k],t[mod1(k+1,3)]),Int[]),i); end
	keep=fill(true,length(T))
	for (i,t) in enumerate(T)
		f=Free(t); nf=sum(f)
		nf==0 && continue
		if nf>=2
			keep[i]=false; continue
		end
		k=findfirst(f); a,b,c=t[k],t[mod1(k+1,3)],t[mod1(k+2,3)]
		if Ang(X[c],X[a],X[b])>165 && !(c in OnFront)              #flat: c (nearly) on the front edge
			keep[i]=false; continue
		end
		ni=normalize(Nrm(t))
		others=[j for kk=1:3 for j in nb[minmax(t[kk],t[mod1(kk+1,3)])] if j!=i]
		(!isempty(others) && all(dot(ni,normalize(Nrm(T[j])))<-0.5 for j in others)) && (keep[i]=false)
	end
	for i in FoldedFlapTriangles(X,T); keep[i]=false; end           #flaps folded back over the mesh
	#sharp spikes of the front (the triangles at a front point span <45°): no rim triangles with inner points
	#of their own fit in there without slivers, so the tip of the spike is cut off
	FrontEdgesAt=Dict{Int,Int}()
	for (e,c) in cnt; c==1 && (FrontEdgesAt[e[1]]=get(FrontEdgesAt,e[1],0)+1; FrontEdgesAt[e[2]]=get(FrontEdgesAt,e[2],0)+1); end
	Span=Dict{Int,Float64}()
	for t in T, k=1:3
		v=t[k]; get(FrontEdgesAt,v,0)==2 || continue
		Span[v]=get(Span,v,0.0)+Ang(X[v],X[t[mod1(k+1,3)]],X[t[mod1(k+2,3)]])
	end
	Sharp=Set(v for (v,a) in Span if a<45)
	if !isempty(Sharp)
		for (i,t) in enumerate(T); any(v in Sharp for v in t) && (keep[i]=false); end
	end
	Removed[:hanging]+=count(!,keep); T=T[keep]

	#2b. Strips one triangle wide: an inner edge from front point to front point (a chord) that cuts the mesh
	#    in two, one side of which has no point off the front (so no rim triangle there can get an inner point
	#    of its own). That side is removed (the smaller side, if both are like that).
	if !any(.!keep) && !isempty(T)
		cnt=EdgeCount(T)
		OnFront=Set(v for (e,c) in cnt if c==1 for v in e)
		nb=Dict{Tuple{Int,Int},Vector{Int}}()
		for (i,t) in enumerate(T), k=1:3; push!(get!(nb,minmax(t[k],t[mod1(k+1,3)]),Int[]),i); end
		function Side(s,cut)                                          #triangles reached from s, not crossing cut
			seen=Set([s]); q=[s]
			while !isempty(q)
				i=pop!(q); t=T[i]
				for k=1:3
					e=minmax(t[k],t[mod1(k+1,3)]); e==cut && continue
					for j in nb[e]; j in seen || (push!(seen,j); push!(q,j)); end
				end
			end
			return seen
		end
		Gone=Set{Int}()
		for (e,L) in nb
			(length(L)==2 && e[1] in OnFront && e[2] in OnFront) || continue
			(L[1] in Gone || L[2] in Gone) && continue
			A=Side(L[1],e); L[2] in A && continue                        #the mesh goes round (a hole): no cut
			B=Side(L[2],e)
			thin(S)=all(v in OnFront for i in S for v in T[i])
			tA=thin(A); tB=thin(B)
			(tA || tB) || continue
			S=(tA && tB) ? (length(A)<=length(B) ? A : B) : (tA ? A : B)
			length(S)<length(T)/2 || continue
			union!(Gone,S)
		end
		if !isempty(Gone)
			Removed[:strip]=get(Removed,:strip,0)+length(Gone)
			T=T[[!(i in Gone) for i in 1:length(T)]]
		end
	end

	#2c. Triangles that cross or overlap others (the BEM cannot have intersections). A separate piece of mesh that
	#    crosses another goes (the one with less area). Within one piece, of two triangles that cross, the one
	#    nearer the front goes (fewest triangles to cross to reach the front; the smaller if equal): the mesh is
	#    peeled back from the front until nothing crosses. Only if both are deep inside does this cut a hole.
	if !isempty(T)
		Pairs=CrossingPairs(X,T)
		if !isempty(Pairs)
			cnt=EdgeCount(T)
			nb=Dict{Tuple{Int,Int},Vector{Int}}()
			for (i,t) in enumerate(T), k=1:3; push!(get!(nb,minmax(t[k],t[mod1(k+1,3)]),Int[]),i); end
			Piece=zeros(Int,length(T)); m=0
			for s0 in eachindex(T)
				Piece[s0]==0 || continue
				m+=1; Piece[s0]=m; q=[s0]
				while !isempty(q)
					i=pop!(q); t=T[i]
					for k=1:3, j in nb[minmax(t[k],t[mod1(k+1,3)])]; Piece[j]==0 && (Piece[j]=m; push!(q,j)); end
				end
			end
			PieceArea=zeros(m); for i in eachindex(T); PieceArea[Piece[i]]+=Area(T[i]); end
			Depth=fill(typemax(Int),length(T)); q=Int[]
			for (i,t) in enumerate(T); any(cnt[minmax(t[k],t[mod1(k+1,3)])]==1 for k=1:3) && (Depth[i]=0; push!(q,i)); end
			while !isempty(q)
				i=popfirst!(q); t=T[i]
				for k=1:3, j in nb[minmax(t[k],t[mod1(k+1,3)])]; Depth[j]>Depth[i]+1 && (Depth[j]=Depth[i]+1; push!(q,j)); end
			end
			Gone=Set{Int}(); GonePieces=Set{Int}()
			for (i,j) in Pairs
				(i in Gone || j in Gone) && continue
				if Piece[i]!=Piece[j]
					push!(GonePieces,PieceArea[Piece[i]]<=PieceArea[Piece[j]] ? Piece[i] : Piece[j])
				else
					push!(Gone,(Depth[i],Area(T[i]))<=(Depth[j],Area(T[j])) ? i : j)
				end
			end
			for i in eachindex(T); Piece[i] in GonePieces && push!(Gone,i); end
			Removed[:crossing]=get(Removed,:crossing,0)+length(Gone)
			Removed[:crossingdeep]=get(Removed,:crossingdeep,0)+count(i->Depth[i]>0 && !(Piece[i] in GonePieces),Gone)
			T=T[[!(i in Gone) for i in eachindex(T)]]
		end
	end

	#3. Non-manifold points: the triangles around a point must form one fan. Where two fans meet at a point (the
	#   front touching itself, a pinch, or two parts of the mesh joined only there) one triangle of the smaller
	#   fan(s) goes per round, the one with the most front edges (the smallest if tied), until one fan is left
	cnt=EdgeCount(T)
	keep=fill(true,length(T))
	for (v,Fans) in PointFans(T)
		length(Fans)>1 || continue
		FanArea=[sum(Area(T[i]) for i in F) for F in Fans]
		cand=[i for (k,F) in enumerate(Fans) if k!=argmax(FanArea) for i in F]
		nf=[sum(Free(T[i])) for i in cand]; cand=cand[nf.==maximum(nf)]
		keep[cand[argmin(Area.(T[cand]))]]=false
	end
	Removed[:pinch]+=count(!,keep); T=T[keep]
	changed=length(T)!=n0
	isempty(T) && break
	changed && continue                                           #collapse only on a tidy front

	#4. Rim triangles sharing an inner point
	P1=permutedims(reduce(hcat,[X[t[1]] for t in T])); P2=permutedims(reduce(hcat,[X[t[2]] for t in T])); P3=permutedims(reduce(hcat,[X[t[3]] for t in T]))
	(FaceNormalVector,MidPoint)=CreateFaceNormalAndMidPoint(P1,P2,P3)
	(newTris,removeIndx,rerunFunc,~,~,~,~)=CollapseEdgeTris(P1,P2,P3,MidPoint,FaceNormalVector)
	if length(removeIndx)>1
		keep=fill(true,length(T)); keep[removeIndx[2:end]].=false
		T=[T[keep]; [[PointId(newTris[r,1:3]),PointId(newTris[r,4:6]),PointId(newTris[r,7:9])] for r=2:size(newTris,1)]]
		Removed[:collapsed]+=length(removeIndx)-1; Removed[:created]+=size(newTris,1)-1
		changed=true
	end
	changed || break
end
isempty(T) && error("CleanEdgeTris: nothing is left of the mesh (is it a mesh of a crack, a few triangles wide at least?)")

#Every triangle faces the same way as its neighbours: each connected piece keeps the way most of its area faced
nb=Dict{Tuple{Int,Int},Vector{Int}}()
for (i,t) in enumerate(T), k=1:3; push!(get!(nb,minmax(t[k],t[mod1(k+1,3)]),Int[]),i); end
Dir(t,a,b)=any(t[k]==a && t[mod1(k+1,3)]==b for k=1:3)
done=falses(length(T)); Flipped=0
for s in 1:length(T)
	done[s] && continue
	piece=[s]; done[s]=true; q=[s]
	while !isempty(q)
		i=popfirst!(q); t=T[i]
		for k=1:3
			a,b=t[k],t[mod1(k+1,3)]
			L=nb[minmax(a,b)]; length(L)==2 || continue
			j=L[1]==i ? L[2] : L[1]; done[j] && continue
			Dir(T[j],a,b) && (T[j]=T[j][[1,3,2]])                    #neighbour must run b→a
			done[j]=true; push!(piece,j); push!(q,j)
		end
	end
end
#Each piece faces the way most of its area did in the input
In=Dict(sort([PointId(Points[Row[Triangles[i,k]],2:4]) for k=1:3])=>[PointId(Points[Row[Triangles[i,k]],2:4]) for k=1:3] for i=1:size(Triangles,1))
done=falses(length(T))
for s in 1:length(T)
	done[s] && continue
	piece=[s]; done[s]=true; q=[s]
	while !isempty(q)
		i=popfirst!(q); t=T[i]
		for k=1:3
			L=nb[minmax(t[k],t[mod1(k+1,3)])]; length(L)==2 || continue
			j=L[1]==i ? L[2] : L[1]; done[j] && continue
			done[j]=true; push!(piece,j); push!(q,j)
		end
	end
	agree=0.0
	for i in piece
		t0=get(In,sort(T[i]),nothing); t0===nothing && continue
		same=any(T[i]==circshift(t0,k) for k=0:2)
		agree+=same ? Area(T[i]) : -Area(T[i])
	end
	if agree<0
		for i in piece; T[i]=T[i][[1,3,2]]; end
	end
	Flipped+=count(i->begin t0=get(In,sort(T[i]),nothing); t0!==nothing && !any(T[i]==circshift(t0,k) for k=0:2) end,piece)
end

Removed[:broken]>0 && println("$(Removed[:broken]) broken (repeated, duplicate or non-manifold) triangles have been removed")
Removed[:hanging]>0 && println("$(Removed[:hanging]) slither / spike triangles hanging off the front have been removed")
get(Removed,:strip,0)>0 && println("$(Removed[:strip]) triangles in strips one triangle wide hanging off the front have been removed")
get(Removed,:crossing,0)>0 && println("$(Removed[:crossing]) triangles that crossed or overlapped others have been removed")
get(Removed,:crossingdeep,0)>0 && @warn "CleanEdgeTris: $(Removed[:crossingdeep]) of the triangles removed because they crossed others were not on the front (this cuts into the mesh)"
Removed[:pinch]>0 && println("$(Removed[:pinch]) triangles have been removed to un-pinch the front")
Removed[:collapsed]>0 && println("$(Removed[:collapsed]) shared inner point edge triangles have been collapsed into $(Removed[:created]) triangles with unique inner points")
Flipped>0 && println("$Flipped triangles have been turned to face the same way as their neighbours")

#Outputs (only the points that are used, numbered in order)
Used=sort(unique(vcat(T...))); New=Dict(v=>k for (k,v) in enumerate(Used))
Points=[collect(1:length(Used)) permutedims(reduce(hcat,X[Used]))]
Triangles=permutedims(reduce(hcat,[[New[v] for v in t] for t in T]))
#Check before handing it on: what is left must be a mesh the BEM can use
(Hard,Soft)=MeshCleanCheck([Points[i,2:4] for i=1:size(Points,1)],[Triangles[i,:] for i=1:size(Triangles,1)])
isempty(Hard) || error("CleanEdgeTris: could not make a clean mesh of this input: "*join(Hard,"; ")*
                       ". (Is the input surface crossing itself, or not orientable?)")
isempty(Soft) || @warn "CleanEdgeTris: the cleaned mesh has "*join(Soft,"; ")
any(==(1),values(EdgeCount(eachrow(Triangles)))) || @warn "CleanEdgeTris: the mesh has no front (it is a closed surface): is that what you meant to give it?"
(P1,P2,P3)=CreateP1P2P3(Triangles,Points)
(FaceNormalVector,MidPoint)=CreateFaceNormalAndMidPoint(Points,Triangles)
return P1,P2,P3,Triangles,Points,MidPoint,FaceNormalVector
end


# Used by CleanEdgeTris and RemoveDodgyNewEdges (not needed elsewhere): the triangles of flaps and fins folded back
# over the mesh, as AdvancingFrontCGAL leaves at the front where it over-fills the point cloud (wrapping a cluster of
# points off the crack, both sides of it, so the surface doubles back). X: points (vectors), T: triangles (vectors
# of point numbers). Two kinds, found by cutting the mesh into pieces along sharp edges:
#  - cut where neighbouring triangles turn back by more than 120°: in each connected part of the mesh the largest
#    piece (by area) is the crack, and every other piece that reaches the front is a flap folded over it;
#  - cut where they turn by more than 60°: a piece that is not the largest, reaches the front, is small (under a
#    tenth of the area of its part) and folds back on itself somewhere (an edge turning back >120° in it or on
#    its edge) is a fin. A crack can kink by 60° or more as it grows (the band of new triangles turns), but it
#    never doubles back on itself, so such a kink is left alone.
# Pieces not reaching the front are kept: removing them would cut a hole in the crack.
function FoldedFlapTriangles(X,T)
	n=length(T); n==0 && return Set{Int}()
	N=[cross(X[t[2]]-X[t[1]],X[t[3]]-X[t[1]]) for t in T]
	A=norm.(N)/2; N=[a>0 ? v/norm(v) : v for (v,a) in zip(N,A)]
	nb=Dict{Tuple{Int,Int},Vector{Int}}()
	for (i,t) in enumerate(T), k=1:3; push!(get!(nb,minmax(t[k],t[mod1(k+1,3)]),Int[]),i); end
	Turn(L,c)=length(L)==2 && dot(N[L[1]],N[L[2]])<c
	Back=cosd(120); Sharp=cosd(60)
	any(Turn(L,Back) for L in values(nb)) || return Set{Int}()
	function Label(c)                                                  #pieces, cut where triangles turn: dot<c
		lab=zeros(Int,n); m=0
		for s=1:n
			lab[s]==0 || continue
			m+=1; lab[s]=m; q=[s]
			while !isempty(q)
				i=pop!(q); t=T[i]
				for k=1:3
					L=nb[minmax(t[k],t[mod1(k+1,3)])]
					Turn(L,c) && continue
					for j in L; lab[j]==0 && (lab[j]=m; push!(q,j)); end
				end
			end
		end
		return lab,m
	end
	(Part,~)=Label(-Inf)
	PartArea=Dict{Int,Float64}(); for i=1:n; PartArea[Part[i]]=get(PartArea,Part[i],0.0)+A[i]; end
	Out=Set{Int}()
	for (c,fin) in ((Back,false),(Sharp,true))
		(Piece,m)=Label(c)
		Area=zeros(m); for i=1:n; Area[Piece[i]]+=A[i]; end
		Main=Dict{Int,Int}()                                           #part => its largest piece
		for i=1:n
			p=Part[i]; (!haskey(Main,p) || Area[Piece[i]]>Area[Main[p]]) && (Main[p]=Piece[i])
		end
		AtFront=Set(Piece[L[1]] for L in values(nb) if length(L)==1)
		Folds=Set(Piece[i] for L in values(nb) if Turn(L,Back) for i in L)
		for i=1:n
			p=Piece[i]; (p==Main[Part[i]] || !(p in AtFront)) && continue
			fin && !(p in Folds && Area[p]<PartArea[Part[i]]/10) && continue
			push!(Out,i)
		end
	end
	return Out
end


# Used by CleanEdgeTris, IsosceliseEdgeTris and GradedRemesh on what they return (and on what they are given), so a
# mesh the BEM cannot use never leaves them silently. X: points (vectors), T: triangles (vectors of point numbers).
# Returns (Hard,Soft): lists of problems. Hard: the mesh is broken (NaN points, unused or coincident points,
# triangles with a repeated point or no area, the same triangle twice, an edge with more than two triangles, a front
# that touches itself, neighbours facing opposite ways, triangles that cross or overlap). Soft: it works but is poor
# (slivers with an angle <MinAngle, folds sharper than 90° between neighbours, parts of the mesh nearly touching; with Rim=true also rim triangles
# that share an inner point or are not isosceles). Overlaps are found with a grid, so this is fast on big meshes.
function MeshCleanCheck(X,T;Rim=false,MinAngle=10.0)
	Hard=String[]; Soft=String[]
	Say(L,n,what)=n>0 && push!(L,"$n $what")
	isempty(T) && (push!(Hard,"no triangles"); return Hard,Soft)
	np=length(X)
	Say(Hard,count(t->any(v->!(1<=v<=np),t),T),"triangles that use points that do not exist")
	isempty(Hard) || return Hard,Soft
	Say(Hard,count(x->!all(isfinite,x),X),"points with NaN or Inf coordinates")
	isempty(Hard) || return Hard,Soft
	used=falses(np); for t in T, v in t; used[v]=true; end
	Say(Hard,count(!,used),"points not used by any triangle")
	Len=[norm(X[t[k]]-X[t[mod1(k+1,3)]]) for t in T for k=1:3]
	L=sort(Len)[cld(length(Len),2)]; L>0 || (L=maximum(Len)); L>0 || (push!(Hard,"all points coincide"); return Hard,Soft)
	Nrm(t)=cross(X[t[2]]-X[t[1]],X[t[3]]-X[t[1]])
	Say(Hard,count(t->length(unique(t))<3,T),"triangles with a repeated point")
	Say(Hard,count(t->length(unique(t))==3 && norm(Nrm(t))<=1e-10*L^2,T),"triangles with no area")
	Say(Hard,length(T)-length(unique(sort(t) for t in T)),"triangles that are there twice")
	cnt=Dict{Tuple{Int,Int},Int}(); dir=Dict{Tuple{Int,Int},Int}(); tris=Dict{Tuple{Int,Int},Vector{Int}}()
	for (i,t) in enumerate(T), k=1:3
		a,b=t[k],t[mod1(k+1,3)]; e=minmax(a,b)
		cnt[e]=get(cnt,e,0)+1; dir[(a,b)]=get(dir,(a,b),0)+1; push!(get!(tris,e,Int[]),i)
	end
	Say(Hard,count(>(2),values(cnt)),"edges with more than two triangles (non-manifold)")
	Say(Hard,count(((e,c),)->c==2 && get(dir,e,0)!=1,collect(cnt)),"edges whose two triangles face opposite ways (flipped normals)")
	fe=Dict{Int,Int}(); for (e,c) in cnt; c==1 && (fe[e[1]]=get(fe,e[1],0)+1; fe[e[2]]=get(fe,e[2],0)+1); end
	Say(Hard,count(>(2),values(fe)),"points where the front touches itself (pinched)")
	Say(Hard,count(((v,F),)->length(F)>1 && get(fe,v,0)<=2,collect(PointFans(T))),"points where separate fans of triangles meet (non-manifold points)")
	Say(Hard,count(t->all(cnt[minmax(t[k],t[mod1(k+1,3)])]==1 for k=1:3),T),"triangles on their own (all three edges on the front)")
	#a grid of cells of size ~L: coincident points, and triangles that cross or overlap (not just touch)
	lo=reduce((a,b)->min.(a,b),X[used]); cs=2L
	Cell(p)=Tuple(floor.(Int,(p-lo)/cs))
	G=Dict{NTuple{3,Int},Vector{Int}}()
	for v in findall(used); push!(get!(G,Cell(X[v]),Int[]),v); end
	near=0
	for v in findall(used), d in Iterators.product(-1:1,-1:1,-1:1)
		for w in get(G,Cell(X[v]).+d,Int[]); w>v && norm(X[v]-X[w])<1e-6*L && (near+=1); end
	end
	Say(Hard,near,"pairs of different points at the same place")
	Say(Hard,length(CrossingPairs(X,T)),"pairs of triangles that cross or overlap (intersections)")
	#poor but usable
	#near contacts: a point closer than L/10 to a triangle that is not next to it (none of the triangle's points is
	#the point or one of its neighbours): the front nearly touching itself, or two sheets nearly meeting, which the
	#BEM integrates badly
	Nb=[Set{Int}() for _ in 1:np]; for t in T, a in t, b in t; push!(Nb[a],b); end
	Gt=Dict{NTuple{3,Int},Vector{Int}}()
	for (i,t) in enumerate(T)
		a=Cell(min.(X[t[1]],X[t[2]],X[t[3]]).-L/10); b=Cell(max.(X[t[1]],X[t[2]],X[t[3]]).+L/10)
		prod(b.-a.+1)>4096 && continue
		for c in Iterators.product((a[k]:b[k] for k=1:3)...); push!(get!(Gt,c,Int[]),i); end
	end
	close=0
	for v in findall(used)
		for i in get(Gt,Cell(X[v]),Int[])
			any(w in Nb[v] for w in T[i]) && continue
			PointTriangleDistance(X[v],X[T[i]]...)<L/10 && (close+=1; break)
		end
	end
	Say(Soft,close,"points closer than 1/10 of an edge length to a part of the mesh they are not joined to (near contacts)")
	N=[normalize(Nrm(t)) for t in T]
	Say(Soft,count(L->length(L)==2 && dot(N[L[1]],N[L[2]])<0,values(tris)),"folds sharper than 90° between neighbouring triangles")
	Ang(t)=minimum(acosd(clamp(dot(normalize(X[t[mod1(k+1,3)]]-X[t[k]]),normalize(X[t[mod1(k+2,3)]]-X[t[k]])),-1,1)) for k=1:3)
	ns=count(t->Ang(t)<MinAngle,T)
	ns>0 && push!(Soft,"$ns slivers (an angle <$(MinAngle)°, the smallest $(round(minimum(Ang.(T)),digits=2))°)")
	if Rim
		apex=Dict{Int,Int}(); notiso=0
		for t in T, k=1:3
			a,b,c=t[k],t[mod1(k+1,3)],t[mod1(k+2,3)]
			cnt[minmax(a,b)]==1 || continue
			apex[c]=get(apex,c,0)+1
			abs(norm(X[c]-X[a])-norm(X[c]-X[b]))>1e-4*norm(X[b]-X[a]) && (notiso+=1)
		end
		Say(Soft,count(>(1),values(apex)),"inner points shared by several rim triangles")
		Say(Soft,notiso,"rim triangles that are not isosceles")
	end
	return Hard,Soft
end

# Do triangles A and B (3 points each) cross or overlap, more than touching along a shared edge or point?
# (separating axes, on copies shrunk very slightly towards their centres, so triangles sharing an edge or a point
# are apart; two triangles in one plane are only apart if an axis in that plane separates them)
# (2026-12-11, speed: the same arithmetic in the same order as before, on tuples of three numbers instead of vectors,
# so that nothing is allocated and every call is compiled once (type-stable): the answers are bit for bit the same.
# The axes loop was an Iterators.flatten over generators of different types: a dynamic call per axis.)
TrianglesCross(A,B)=TrianglesCrossPoints(CrossPoint(A[1]),CrossPoint(A[2]),CrossPoint(A[3]),
                                          CrossPoint(B[1]),CrossPoint(B[2]),CrossPoint(B[3]))

# a point as a tuple of three Float64 (what TrianglesCrossPoints works on)
CrossPoint(p)=(Float64(p[1]),Float64(p[2]),Float64(p[3]))
CrossAdd(a,b)=(a[1]+b[1],a[2]+b[2],a[3]+b[3])
CrossSub(a,b)=(a[1]-b[1],a[2]-b[2],a[3]-b[3])
CrossCross(a,b)=(a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])          #as LinearAlgebra.cross
CrossDot(a,b)=a[1]*b[1]+a[2]*b[2]+a[3]*b[3]               # equals LinearAlgebra.dot of two 3-vectors (BLAS), bit for bit
CrossShrink(p,c,s)=(c[1]+s*(p[1]-c[1]),c[2]+s*(p[2]-c[2]),c[3]+s*(p[3]-c[3]))

# TrianglesCross on the six corner points (tuples of three Float64)
function TrianglesCrossPoints(A1,A2,A3,B1,B2,B3)
	s=1-1e-5
	ca=((A1[1]+A2[1])+A3[1],(A1[2]+A2[2])+A3[2],(A1[3]+A2[3])+A3[3]); ca=(ca[1]/3,ca[2]/3,ca[3]/3)
	cb=((B1[1]+B2[1])+B3[1],(B1[2]+B2[2])+B3[2],(B1[3]+B2[3])+B3[3]); cb=(cb[1]/3,cb[2]/3,cb[3]/3)
	A1=CrossShrink(A1,ca,s); A2=CrossShrink(A2,ca,s); A3=CrossShrink(A3,ca,s)
	B1=CrossShrink(B1,cb,s); B2=CrossShrink(B2,cb,s); B3=CrossShrink(B3,cb,s)
	ea1=CrossSub(A2,A1); ea2=CrossSub(A3,A2); ea3=CrossSub(A1,A3)
	eb1=CrossSub(B2,B1); eb2=CrossSub(B3,B2); eb3=CrossSub(B1,B3)
	na=CrossCross(ea1,ea2); nb=CrossCross(eb1,eb2)
	sc=max(max(norm(ea1),norm(ea2),norm(ea3)),max(norm(eb1),norm(eb2),norm(eb3)))
	tol=1e-10*sc+1e-14*max(abs(A1[1]),abs(A1[2]),abs(A1[3]),abs(B1[1]),abs(B1[2]),abs(B1[3]))    #(rounding, also far from the origin)
	small=1e-12*sc^2
	#the axes in the order of before: the two normals, the 9 edge-edge cross products, the 6 in-plane edge normals
	CrossSeparates(na,A1,A2,A3,B1,B2,B3,tol,small) && return false
	CrossSeparates(nb,A1,A2,A3,B1,B2,B3,tol,small) && return false
	for x in (ea1,ea2,ea3), y in (eb1,eb2,eb3)
		CrossSeparates(CrossCross(x,y),A1,A2,A3,B1,B2,B3,tol,small) && return false
	end
	for e in (ea1,ea2,ea3); CrossSeparates(CrossCross(na,e),A1,A2,A3,B1,B2,B3,tol,small) && return false; end
	for e in (eb1,eb2,eb3); CrossSeparates(CrossCross(nb,e),A1,A2,A3,B1,B2,B3,tol,small) && return false; end
	return true
end

# does the axis ax (not normalised) separate the triangles A and B by more than tol? (false for an axis shorter than
# sqrt(small): skipped)
function CrossSeparates(ax,A1,A2,A3,B1,B2,B3,tol,small)
	nx=norm(ax); nx<=small && return false
	ax=(ax[1]/nx,ax[2]/nx,ax[3]/nx)
	pa=(CrossDot(A1,ax),CrossDot(A2,ax),CrossDot(A3,ax)); pb=(CrossDot(B1,ax),CrossDot(B2,ax),CrossDot(B3,ax))
	return maximum(pa)<minimum(pb)-tol || maximum(pb)<minimum(pa)-tol
end


# Number of triangles on each edge (point numbers, smaller first). T: triangles (vectors or matrix rows)
function EdgeCount(T)
	cnt=Dict{Tuple{Int,Int},Int}()
	for t in T, k=1:3; e=minmax(t[k],t[mod1(k+1,3)]); cnt[e]=get(cnt,e,0)+1; end
	return cnt
end


# Pairs (i,j) of triangles of T (vectors of point numbers into X) that cross or overlap (TrianglesCross), found
# with a grid of cells about two typical edge lengths wide, so only nearby triangles are compared.
# (2026-12-11, speed: the same grid, the same pairs tested in the same order, on the points as tuples (TrianglesCrossPoints,
# type-stable). The answer for the last few meshes asked is kept (CrossingPairsMemo): GradedRemesh, IsosceliseEdgeTris
# and MeshCleanCheck asked for the same mesh up to three times in a row.)
function CrossingPairs(X,T)
	isempty(T) && return Tuple{Int,Int}[]
	XT=[CrossPoint(x) for x in X]; TT=[(Int(t[1]),Int(t[2]),Int(t[3])) for t in T]
	Hit=CrossingPairsRecall(XT,TT)
	Hit===nothing || return copy(Hit)
	Pairs=CrossingPairsPoints(XT,TT)
	CrossingPairsKeep!(XT,TT,Pairs)
	return Pairs
end

function CrossingPairsPoints(XT::Vector{NTuple{3,Float64}},TT::Vector{NTuple{3,Int}})
	Pairs=Tuple{Int,Int}[]
	Len=[norm(CrossSub(XT[t[k]],XT[t[mod1(k+1,3)]])) for t in TT for k=1:3]
	L=sort(Len)[cld(length(Len),2)]; L>0 || (L=maximum(Len)); L>0 || return Pairs
	lo=XT[TT[1][1]]
	for t in TT, v in t; p=XT[v]; lo=(min(lo[1],p[1]),min(lo[2],p[2]),min(lo[3],p[3])); end
	cs=2L
	G=Dict{NTuple{3,Int},Vector{Int}}(); Big=Int[]
	for (i,t) in enumerate(TT)
		p1=XT[t[1]]; p2=XT[t[2]]; p3=XT[t[3]]
		a=CrossCell((min(p1[1],p2[1],p3[1]),min(p1[2],p2[2],p3[2]),min(p1[3],p2[3],p3[3])),lo,cs)
		b=CrossCell((max(p1[1],p2[1],p3[1]),max(p1[2],p2[2],p3[2]),max(p1[3],p2[3],p3[3])),lo,cs)
		if (b[1]-a[1]+1)*(b[2]-a[2]+1)*(b[3]-a[3]+1)>4096             #a huge triangle: compare with all
			push!(Big,i); continue
		end
		for c3 in a[3]:b[3], c2 in a[2]:b[2], c1 in a[1]:b[1]          #(the order of Iterators.product, as before)
			push!(get!(()->Int[],G,(c1,c2,c3)),i)
		end
	end
	Seen=Set{Tuple{Int,Int}}()
	for L2 in values(G), x=1:length(L2), y=x+1:length(L2); CrossingPairsTest!(Pairs,Seen,XT,TT,L2[x],L2[y]); end
	for i in Big, j in eachindex(TT); CrossingPairsTest!(Pairs,Seen,XT,TT,i,j); end
	return Pairs
end

CrossCell(p,lo,cs)=(floor(Int,(p[1]-lo[1])/cs),floor(Int,(p[2]-lo[2])/cs),floor(Int,(p[3]-lo[3])/cs))

function CrossingPairsTest!(Pairs,Seen,XT,TT,i,j)
	i==j && return
	(i,j)=minmax(i,j); (i,j) in Seen && return
	push!(Seen,(i,j))
	a=TT[i]; b=TT[j]
	TrianglesCrossPoints(XT[a[1]],XT[a[2]],XT[a[3]],XT[b[1]],XT[b[2]],XT[b[3]]) && push!(Pairs,(i,j))
	return
end

# the answers of CrossingPairs for the last few meshes (points and triangles compared exactly)
const CrossingPairsMemo=Tuple{Vector{NTuple{3,Float64}},Vector{NTuple{3,Int}},Vector{Tuple{Int,Int}}}[]
const CrossingPairsMemoLock=ReentrantLock()
function CrossingPairsRecall(XT,TT)
	lock(CrossingPairsMemoLock) do
		for (X0,T0,P0) in CrossingPairsMemo
			(isequal(T0,TT) && isequal(X0,XT)) && return P0
		end
		return nothing
	end
end
function CrossingPairsKeep!(XT,TT,Pairs)
	lock(CrossingPairsMemoLock) do
		pushfirst!(CrossingPairsMemo,(XT,TT,copy(Pairs)))
		length(CrossingPairsMemo)>4 && pop!(CrossingPairsMemo)
	end
	return
end


# Distance from point p to the triangle a,b,c (closest point by regions: Ericson, Real-Time Collision Detection 5.1.5)
function PointTriangleDistance(p,a,b,c)
	ab=b-a; ac=c-a; ap=p-a
	d1=dot(ab,ap); d2=dot(ac,ap); (d1<=0 && d2<=0) && return norm(p-a)
	bp=p-b; d3=dot(ab,bp); d4=dot(ac,bp); (d3>=0 && d4<=d3) && return norm(p-b)
	vc=d1*d4-d3*d2; (vc<=0 && d1>=0 && d3<=0) && return norm(p-(a+d1/(d1-d3)*ab))
	cp=p-c; d5=dot(ab,cp); d6=dot(ac,cp); (d6>=0 && d5<=d6) && return norm(p-c)
	vb=d5*d2-d1*d6; (vb<=0 && d2>=0 && d6<=0) && return norm(p-(a+d2/(d2-d6)*ac))
	va=d3*d6-d5*d4; (va<=0 && (d4-d3)>=0 && (d5-d6)>=0) && return norm(p-(b+(d4-d3)/((d4-d3)+(d5-d6))*(c-b)))
	den=1/(va+vb+vc); return norm(p-(a+ab*vb*den+ac*vc*den))
end


# For each point, the fans of triangles around it: groups of the triangles using the point that are joined across
# edges from the point. On a clean mesh every point has one fan. T: triangles (vectors of point numbers).
function PointFans(T)
	At=Dict{Int,Vector{Int}}()
	for (i,t) in enumerate(T), v in unique(t); push!(get!(At,v,Int[]),i); end
	Fans=Dict{Int,Vector{Vector{Int}}}()
	for (v,L) in At
		left=Set(L); F=Vector{Vector{Int}}()
		while !isempty(left)
			s=pop!(left); fan=[s]; q=[s]
			while !isempty(q)
				i=pop!(q)
				for w in T[i]
					w==v && continue
					for j in collect(left); (w in T[j]) && (delete!(left,j); push!(fan,j); push!(q,j)); end
				end
			end
			push!(F,fan)
		end
		Fans[v]=F
	end
	return Fans
end
