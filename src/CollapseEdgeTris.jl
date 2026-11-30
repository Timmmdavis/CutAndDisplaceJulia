raw"""
	(newTris,removeIndx,rerunFunc,P1,P2,P3,MidPoint)=CollapseEdgeTris(P1,P2,P3,MidPoint,FaceNormalVector)

Collapses rim triangles (triangles with one edge on the crack front) that share an inner point into one
triangle, so each front edge gets an inner point of its own:

	  p0  p1  p2  p3          p0          p3
	‾‾‾\‾‾|‾‾|‾‾/‾‾‾   -->   ‾‾‾\‾‾‾‾‾‾‾‾/‾‾‾
	....\ | |  /....         ....\      /....
	.....\| | /.....         .....\    /.....
	......\|/.......         ......\  /......
	        c                        c

A run of consecutive front edges p0-p1, p1-p2 ... whose triangles all use the inner point c becomes the
one triangle p0-pk-c (the front points between are dropped). A run (or the longest part of it, taken from
its start) is only collapsed when that is safe:
 - c is not itself on the front, and the run does not go all round c;
 - the new edge p0-pk is not already in the mesh (that would make a duplicate / non-manifold triangle);
 - the new triangle faces the same way as each triangle it replaces (no fold), and the angle it spans at c
   is below 180°;
 - no dropped front point lies inside the new triangle (the front only gets cut back, never pushed out
   over other triangles), and it keeps at least 1/4 of the area of the triangles it replaces;
 - the new triangle is not a worse sliver than those it replaces;
 - the crack front keeps its shape: every dropped front point lies on the new edge p0-pk (within 0.1% of
   its length), or the run is bunched-up points (every front edge in it shorter than 1/4 of the typical
   front edge). Collapsing a run on a curved front would cut the corner off, and on a front that does not
   propagate this would happen again every step, so the front would creep inwards.
Runs that cannot be collapsed are left exactly as they are (IsosceliseEdgeTris then gives each of their
front edges its own inner point); triangles are only ever removed together with their replacement.

Outputs (as before): newTris, one row per new triangle [P1 P2 P3] (9 columns), and removeIndx, the rows of
P1,P2,P3 to remove; both start with one dummy row/value (NaN row and -1000). rerunFunc=1 if anything was
collapsed (run again on the new mesh to catch more), else 0. P1,P2,P3,MidPoint are returned unchanged.
"""
function CollapseEdgeTris(P1,P2,P3,MidPoint,FaceNormalVector)

	newTris=fill(NaN,1,9)
	removeIndx=[-1000]
	n=size(P1,1)
	n==0 && return newTris,removeIndx,0,P1,P2,P3,MidPoint

	#Topology from the corner coordinates (identical coordinates = the same point)
	Id=Dict{NTuple{3,Float64},Int}(); X=Vector{Vector{Float64}}()
	function PointId(p)
		k=(Float64(p[1]),Float64(p[2]),Float64(p[3]))
		get!(Id,k) do; push!(X,collect(k)); length(X); end
	end
	T=[[PointId(P1[i,:]),PointId(P2[i,:]),PointId(P3[i,:])] for i=1:n]
	cnt=Dict{Tuple{Int,Int},Int}()
	for t in T, k=1:3; e=minmax(t[k],t[mod1(k+1,3)]); cnt[e]=get(cnt,e,0)+1; end
	Front(a,b)=get(cnt,minmax(a,b),0)==1
	OnFront=Set(v for (e,c) in cnt if c==1 for v in e)

	#Rim triangles by the start of their front edge a→b (as it runs in the triangle): (triangle, b, c)
	Out=Dict{Int,Vector{Tuple{Int,Int,Int}}}()                      #front edges leaving each point
	for (i,t) in enumerate(T)
		length(unique(t))<3 && continue
		for k=1:3
			a,b,c=t[k],t[mod1(k+1,3)],t[mod1(k+2,3)]
			Front(a,b) && push!(get!(Out,a,Tuple{Int,Int,Int}[]),(i,b,c))
		end
	end
	#rim triangle (exactly one front edge) with a free inner point, whose front edge starts at a
	function RimAt(a)
		haskey(Out,a) && length(Out[a])==1 || return nothing              #pinched or no front: leave
		(i,b,c)=Out[a][1]
		t=T[i]; nf=count(k->Front(t[k],t[mod1(k+1,3)]),1:3)
		(nf==1 && !(c in OnFront)) || return nothing
		return (i,a,b,c)
	end

	In=Dict{Int,Vector{Int}}()                                         #front edges arriving at each point
	for (a,L) in Out, (i,b,c) in L; push!(get!(In,b,Int[]),a); end
	Prev(r)=(L=get(In,r[2],Int[]); length(L)==1 ? RimAt(L[1]) : nothing)   #rim triangle of the front edge before

	Nrm(p,q,r)=cross(q-p,r-p)
	MinAngle(p,q,r)=minimum(acosd(clamp(dot(u,v)/(norm(u)*norm(v)),-1,1)) for (u,v) in ((q-p,r-p),(p-q,r-q),(p-r,q-r)))
	Area(p,q,r)=norm(Nrm(p,q,r))/2
	Edges=Set(keys(cnt))
	FrontLen=[norm(X[e[1]]-X[e[2]]) for (e,c) in cnt if c==1]
	TypicalFront=isempty(FrontLen) ? 0.0 : sort(FrontLen)[cld(length(FrontLen),2)]     #median front edge
	#can the run R (rim triangles (i,a,b,c), consecutive along the front, same c) become one triangle?
	function Collapsible(R)
		length(R)<2 && return false
		p0=R[1][2]; pk=R[end][3]; c=R[1][4]
		(p0==pk || minmax(p0,pk) in Edges) && return false
		nn=Nrm(X[p0],X[pk],X[c]); norm(nn)>0 || return false
		for (i,a,b,_) in R
			ni=Nrm(X[a],X[b],X[c])
			dot(normalize(nn),normalize(ni))>0.5 || return false            #no fold (and <60° turn)
		end
		AngleSum=sum(acosd(clamp(dot(normalize(X[a]-X[c]),normalize(X[b]-X[c])),-1,1)) for (i,a,b,_) in R)
		AngleSum<180 || return false
		chord=X[pk]-X[p0]; m=normalize(cross(chord,nn))                  #in the plane, away from c
		for (i,a,b,_) in R[2:end]
			dot(X[a]-X[p0],m)>=-0.01*norm(chord) || return false            #front point inside the new triangle
		end
		Area(X[p0],X[pk],X[c])>=sum(Area(X[a],X[b],X[c]) for (i,a,b,_) in R)/4 || return false
		MinAngle(X[p0],X[pk],X[c])>=min(15.0,minimum(MinAngle(X[a],X[b],X[c]) for (i,a,b,_) in R)) || return false
		#the front keeps its shape: dropped points on the new edge, or the run is bunched-up points
		L=norm(chord)
		straight=all(norm(cross(X[a]-X[p0],chord))/L<=1e-3*L for (i,a,b,_) in R[2:end])
		bunched=all(norm(X[b]-X[a])<0.25*TypicalFront for (i,a,b,_) in R)
		(straight || bunched) || return false
		return true
	end

	Used=Set{Int}()
	for a0 in sort(collect(keys(Out)))
		r=RimAt(a0); r===nothing && continue
		r[1] in Used && continue
		#only start at the beginning of a run (the front edge before has another inner point), unless the
		#run goes all the way round its loop (then any start will do)
		x=Prev(r); allround=false; steps=0
		while x!==nothing && x[4]==r[4]
			(x[1]==r[1] || (steps+=1)>length(T)) && (allround=true; break)
			x=Prev(x)
		end
		(Prev(r)!==nothing && Prev(r)[4]==r[4] && !allround) && continue
		#the run from a0
		Run=[r]
		while true
			nx=RimAt(Run[end][3])
			(nx===nothing || nx[4]!=r[4] || nx[1]==Run[1][1] || nx[1] in Used) && break
			push!(Run,nx)
		end
		#collapse it greedily from its start: longest collapsible part, then carry on after it
		s=1
		while s<length(Run)
			e=s
			while e<length(Run) && Collapsible(Run[s:e+1]); e+=1; end
			if e>s
				p0=Run[s][2]; pk=Run[e][3]; c=Run[s][4]
				newTris=[newTris; X[p0]' X[pk]' X[c]']
				for x in Run[s:e]; push!(removeIndx,x[1]); push!(Used,x[1]); end
				push!(Edges,minmax(p0,pk))
				s=e+1
			else
				s+=1
			end
		end
	end

	rerunFunc=length(removeIndx)>1 ? 1 : 0
	return newTris,removeIndx,rerunFunc,P1,P2,P3,MidPoint
end


function GrabPoint(PointsIdxList,P1,P2,P3,j)
#Extract the points on the current bit of the edge
Point=[0. 0. 0.]
Indx=0
for k=1:3
	Idx=PointsIdxList[j,k]
	if Idx==0
		continue
	elseif k==1
		Point=P1[Idx,:]
		Indx=Idx
	elseif k==2
		Point=P2[Idx,:]
		Indx=Idx
	elseif k==3
		Point=P3[Idx,:]
		Indx=Idx
	end
end

return Point,Indx
end
