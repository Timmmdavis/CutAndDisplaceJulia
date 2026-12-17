# Graded remeshing of a crack surface: small triangles at the crack front (tipline), growing
# row by row to the normal size inside. Works for flat and curved (dish shaped, warped) cracks.
#
#   (Points,Triangles)=GradedRemesh(Points,Triangles,h,hf,BuildCGAL.GradedRemeshingCGAL;growth=1.3,Rows=1)
#
#   Points,Triangles  the crack mesh (as from OFFReader); the mesh border is taken as the front
#   h                 target edge length inside the crack
#   hf                edge length along the front (the tip elements), hf <= h
#   GradedRemesher    the CGAL step, BuildCGAL.GradedRemeshingCGAL (passed in so that
#                     CutAndDisplaceJulia itself does not depend on BuildCGAL)
#   growth            size ratio from one row of triangles to the next (1.3 gives triangles with
#                     all angles above ~24 degrees)
#   FrontCleanup      true: first a uniform remesh at h (the same CGAL remeshing as
#                     PolygonRemeshingCGAL: short front edges are collapsed, front vertices slide
#                     along the front), so the spline goes through evenly spaced points. Use this
#                     in the propagation loop: the mesh from AdvancingFrontCGAL has unevenly spaced
#                     front points (and small zigzags) that a spline through every point turns
#                     into spikes. Smooth runs of front points (the front from the last
#                     GradedRemesh where the crack did not propagate) are held fixed, so a front
#                     that does not propagate stays where it is; the uneven new points are evened
#                     out. Corners at the end of such a run (e.g. where a propagating stretch meets one
#                     held at a stress barrier) are held too (HoldCorners), and when every front point is
#                     held the clean-up is skipped (it could only move the front). Default false: every
#                     front point is kept.
#   HoldCorners       (FrontCleanup only) true (default): a corner of an ~hf-spaced front (turn 30-90°)
#                     next to a smooth run is held, as described above; turns with no smooth run next to
#                     them (a zigzag) are still evened out. false: only the smooth points are held (the
#                     clean-up of ffe607f and before: corners are rounded off by up to ~0.5hf).
#   Rows              number of rows of hand-placed triangles at the front (default 1). 1: the tip
#                     (rim) triangles only, as before. 2 or more: further rows inwards, each a strip of
#                     near-equilateral triangles of edge ~hf and the same depth (the triangles behind the
#                     tip row, e.g. the "ribbon" of a fluid-driven crack, keep a constant distance back
#                     from the front); the graded rows start behind the last of them.
#   TidyAngle         (Rows > 1) a row of triangles behind the tip row, and the seam between the last row and
#                     the graded inside, is tidied (step 4b) only when it has an angle below TidyAngle degrees
#                     (default 15). The tidy-up costs ~1-3 s per row and changes nothing on a good row.
#   PinRows           (Rows > 1, default true) a row point that falls within 0.05hf of a vertex of the input mesh takes
#                     that vertex's position: in a propagation loop (the input is the last GradedRemesh mesh) the row
#                     lines behind a held stretch of front then come back exactly where they were.
#   AvoidRowsNear     (internal, set by the second pass of step 6) points near which the rows 2..Rows are left out.
#
# What it does:
#  1. Front: new front points every ~hf along a smooth closed curve (centripetal Catmull-Rom
#     spline) through the ORIGINAL front points. The original front points are kept, so the
#     points made by PropagateFracture are honoured exactly, and the tipline gets no corners at
#     the old vertices.
#  2. Tip triangles: for every front edge a point is placed at the apex of the equilateral
#     triangle on that edge, on the crack surface. Each front edge then has its own inner point,
#     which is the rim triangle shape the stress intensity formula in StressIntensity3D needs
#     (what CleanEdgeTris + IsosceliseEdgeTris produce on a uniform mesh).
#     With Rows > 1 (2b) further lines of fixed points ("pseudo tip-lines") are placed at CONSTANT DEPTH
#     k*sqrt(3)/2*hl behind the front (line k; hl the mean front edge, <= hf): one point per segment of the line
#     before, half a spacing along (GradedRemeshRowLineAtDepth), points merged or added only where the spacing
#     leaves 0.6-1.6 hl (tight bends). With PinRows a row point within 0.05hf of an input vertex takes its
#     position, so in a propagation loop the rows behind a held stretch of front come back exactly.
#  3. CGAL (cgal_tools/src/graded_remeshing.cpp in BuildCGAL): isotropic remeshing with target
#     edge length min(h, hf + c*distance-from-front), keeping the front edges and the apex points
#     fixed, then angle smoothing. New vertices are put back onto the input surface. Where CGAL leaves
#     two front edges' triangles sharing an inner vertex, one gets a new inner vertex of its own
#     (GradedRemeshOwnRimVertices), so no front point is ever dropped by the rim clean-up.
#     3c. Rows > 1: the band between the front and the last line is rebuilt by hand, each row a strip of staggered
#     triangles between two held lines (GradedRemeshStructuredBand, GradedRemeshZipper); CGAL's mesh is kept only
#     inside the last line, and the small gaps between that line and CGAL's border are filled inside the line
#     (GradedRemeshFillGaps), so the last line is held like a front. Where that cannot be done (rows thicker than
#     a narrow part of the crack, lines that fold at a sharp wave of the front) the band is left as CGAL made it.
#  4. Curved cracks: CGAL leaves new vertices on the input's flat facets. Every inner vertex is
#     moved onto a smooth surface (a quadric fitted by moving least squares) through the ORIGINAL
#     vertices. On a flat crack (all points in one plane) this would change nothing, so it is skipped.
#     4b. Rows > 1: a row (and in 5b the seam behind the last row) that has a thin triangle is tidied with
#     CleanEdgeTris + IsosceliseEdgeTris, the line in front of it taken as the front
#     (GradedRemeshCleanInnerRow). The tidied mesh is kept only when it has no new hard defect and the
#     triangles it made are no worse than those it replaced (GradedRemeshTidyVerdict).
#  5. IsosceliseEdgeTris: rim triangles exactly isosceles, thin triangles near the front tidied up.
#  6. The result is checked (GradedMeshDefects: non-manifold, pinched front, triangles with three front
#     edges, crossing or folded triangles, zero-area triangles, angles < 10 degrees). With Rows > 1 a mesh
#     whose only defect is small angles is made once more without the rows 2..Rows near them (the tip row
#     alone there, as with Rows = 1); one that still fails is made with Rows = 1, and the best of the
#     meshes made is returned. With Rows = 1 the defects are only reported (println).
# A broken input mesh, or a pinched or folded front, or one with sharp (<45°) spikes, is tidied first with
# CleanEdgeTris.
# Apex points (2) are only inserted where they lie over the mesh and cannot fold it.
# Running CleanEdgeTris + IsosceliseEdgeTris afterwards leaves the front unchanged.
#
# Notes for curved cracks:
#  - "Distance from the front" in (3) is a straight-line distance. On a curved sheet that is
#    never longer than the distance along the sheet, so the mesh can only come out finer than
#    asked, never coarser.
#  - The surface used in (4) is fitted within ~2.5 input edge lengths of each point, so the
#    input mesh must resolve the curvature (as it does for the remeshed meshes in the loop).
function GradedRemesh(Points,Triangles,h,hf,GradedRemesher;growth=1.3,FrontCleanup=false,Rows=1,TidyAngle=15.0,
                      HoldCorners=true,PinRows=true,AvoidRowsNear=nothing)

	hf<=h || error("GradedRemesh: the front size hf ($hf) must not be larger than h ($h)")
	(Rows isa Integer && Rows>=1) || error("GradedRemesh: Rows ($Rows) must be a whole number >= 1")
	Points0=copy(Points); Triangles0=copy(Triangles)     #(for the second pass of step 6)
	#A front that touches itself (pinched), or flaps folded back over the mesh, cannot be remeshed (CGAL folds the
	#mesh over there): tidy the front first (as CleanEdgeTris does in the loop). A tidy mesh is used as it is.
	cnt=Dict{Tuple{Int,Int},Int}()
	for t in eachrow(Triangles), k=1:3; e=minmax(t[k],t[mod1(k+1,3)]); cnt[e]=get(cnt,e,0)+1; end
	FrontEdgesAt=Dict{Int,Int}()
	for (e,c) in cnt; c==1 && (FrontEdgesAt[e[1]]=get(FrontEdgesAt,e[1],0)+1; FrontEdgesAt[e[2]]=get(FrontEdgesAt,e[2],0)+1); end
	Row=Dict(Int(Points[i,1])=>i for i=1:size(Points,1))
	Xv=[Points[i,2:4] for i=1:size(Points,1)]; Tv=[[Row[v] for v in t] for t in eachrow(Triangles)]
	Span=Dict{Int,Float64}()                                         #angle the triangles span at each front point
	for t in Tv, k=1:3
		v=t[k]; get(FrontEdgesAt,Int(Points[v,1]),0)==2 || continue
		a=Xv[t[mod1(k+1,3)]]-Xv[v]; b=Xv[t[mod1(k+2,3)]]-Xv[v]
		Span[v]=get(Span,v,0.0)+acosd(clamp(dot(a,b)/(norm(a)*norm(b)),-1,1))
	end
	if any(>(2),values(FrontEdgesAt)) || any(>(2),values(cnt)) || any(<(45),values(Span)) || !isempty(FoldedFlapTriangles(Xv,Tv)) ||
	   Points[:,1]!=1:size(Points,1) || !isempty(MeshCleanCheck(Xv,Tv)[1])
		println("GradedRemesh: the input mesh is broken, or its front is pinched, folded or has sharp spikes; tidying it first (CleanEdgeTris)")
		(~,~,~,Triangles,Points,~,~)=CleanEdgeTris(Points,Triangles)
	end
	any(==(1),values(EdgeCount(eachrow(Triangles)))) ||
		error("GradedRemesh: the mesh has no front (it is a closed surface), so there is nothing to grade towards")
	X0=Points[:,2:4]                         #the original surface
	N0=GradedRemeshVertexNormals(X0,Triangles)
	R=2.5*GradedRemeshMeanEdgeLength(X0,Triangles)

	#0. Optional clean-up of the front: uniform remesh at h (as PolygonRemeshingCGAL). Smooth runs of
	#   front points are held fixed (thinned to >= 0.75hf apart, GradedRemeshGoodFrontPoints): that is
	#   the front of the last GradedRemesh wherever the crack did not propagate. Without this the clean-up
	#   removes about every other one of them each step (they are hf apart and it remeshes at h), and the
	#   spline through the rest cuts a little off a curved front, so a front that is not propagating (the
	#   base of a rising crack) creeps inwards step by step.
	#   Corners at the end of such a run (a front point with both its front edges 0.5-2.5hf long, turning by less
	#   than 90°, with two smooth points next to it on one side: e.g. where a propagating stretch meets a stretch held
	#   at a stress barrier) are held as well (HoldCorners): the clean-up at h (often many times hf) moved or dropped
	#   them, and the spline through the rest then cut the corner (front area lost, or a front that crossed itself, in
	#   FluidFracture2D's stress-barrier re-meshes). Turns with no smooth run next to them (a zigzag of new points)
	#   are not held, so the clean-up still evens them out.
	#   When every front point is held the clean-up can only move the front, so it is skipped (one CGAL call less).
	if FrontCleanup
		Keep=GradedRemeshGoodFrontPoints(Points[:,2:4],Triangles,hf;MaxCorner=HoldCorners ? 90.0 : 0.0)
		NFront=length(unique([i for L in GradedRemeshBorderLoops(Triangles) for i in L]))
		if length(Keep)<NFront
			KeepX=Points[Keep,2:4]
			(Points,Triangles)=GradedRemeshRunCGAL(GradedRemesher,Points,Triangles,h,h,Keep;
			                                       ProtectFront=false,smooth=0)
			#CGAL's last relaxation can slide a free front point up against a held one: collapse such very short
			#front edges onto the held point (they would give sliver tip triangles)
			isempty(Keep) || ((Points,Triangles)=GradedRemeshCollapseShortFront(Points,Triangles,KeepX,0.5hf))
		end
	end

	#1. Front points every ~hf on the smooth front through the original front points
	(X,T,Loops)=GradedRemeshResampleFront(Points[:,2:4],Triangles,hf)

	#2. One inner point per front edge at the apex of its equilateral triangle, on the surface.
	#   Skipped where it would come within 0.6hf of a point already placed (very tight bends).
	Placed=[X[i] for L in Loops for i in L]
	Apex=Vector{Vector{Float64}}()
	Lines=[Tuple{Vector{Float64},Vector{Float64}}[] for L in Loops]   #(point, inward direction) of each row, in order
	for (li,L) in enumerate(Loops), k in eachindex(L)
		a=X[L[k]]; b=X[L[mod1(k+1,length(L))]]; e=b-a
		mid=(a+b)/2
		m=normalize(cross(GradedRemeshSurfaceNormal(mid,X0,N0,R),e))  #in the surface, ⟂ to the edge
		#make sure m points into the crack: towards the third vertex of the edge's triangle
		t=T[findfirst(t->(L[k] in t)&&(L[mod1(k+1,length(L))] in t),T)]
		c=X[first(setdiff(t,[L[k],L[mod1(k+1,length(L))]]))]
		dot(m,c-mid)<0 && (m=-m)
		p=GradedRemeshMLSProject(mid+sqrt(3)/2*norm(e)*m,X0,N0,R)
		Rows>1 && PinRows && (p=GradedRemeshPin(p,X0,hf))
		minimum(norm(p-q) for q in Placed)<0.6hf && continue
		push!(Apex,p); push!(Placed,p); push!(Lines[li],(p,m))
	end
	Fixed=[GradedRemeshInsertPoint!(X,T,p;MoveVertex=Rows>1) for p in Apex]
	RowLines=[[[X[i] for i in L],[pm[1] for pm in Lines[li]]] for (li,L) in enumerate(Loops)]   #line 0 (front), 1, ... of each loop
	Rows>1 || (Lines=[[Line[k] for k in eachindex(Line) if Fixed[findfirst(q->q===Line[k][1],Apex)]>0] for Line in Lines])
	Apex=Apex[Fixed.>0]; Fixed=Fixed[Fixed.>0]           #apex points that would have folded the mesh are dropped

	#2b. Rows > 1: further lines of fixed points at CONSTANT DEPTH behind the front: line k (line 1 = the apex
	#    points of step 2) at k*sqrt(3)/2*hl, hl the mean front edge length of the loop (<= hf; step 1 keeps the
	#    original front points, so front edges can be shorter than hf), one point per segment of the line before,
	#    staggered half a spacing against it, merged or added only where the spacing leaves 0.6-1.6 hl
	#    (GradedRemeshRowLineAtDepth). Each row is then a strip of near-equilateral triangles of the same
	#    thickness all round the loop, all held fixed in step 3 (the size stays hf through them: band = Rows rows)
	#    and rebuilt as such in step 3c. A point within 0.6hl of a point already placed is skipped, and a
	#    line shorter than 4hl (a narrow end) ends the rows of that loop. Points within (Rows+1)hf of
	#    AvoidRowsNear (second pass of step 6) are left out.
	for row=2:Rows
		Next=[Tuple{Vector{Float64},Vector{Float64}}[] for Line in Lines]
		for (li,Line) in enumerate(Lines)
			length(Line)<3 && continue
			Front=[X[i] for i in Loops[li]]
			hl=min(hf,sum(norm(Front[mod1(k+1,length(Front))]-Front[k]) for k in eachindex(Front))/length(Front))
			Cand=GradedRemeshRowLineAtDepth(Line,Front,row*sqrt(3)/2*hl,hl,X0,N0,R)
			Cand===nothing && continue
			for (p,m) in Cand
				PinRows && (p=GradedRemeshPin(p,X0,hf))
				minimum(norm(p-q) for q in Placed)<0.6hl && continue
				AvoidRowsNear!==nothing && any(c->norm(p-c)<(Rows+1)*hf,AvoidRowsNear) && continue
				push!(Placed,p); push!(Next[li],(p,m))
			end
		end
		for (li,Line) in enumerate(Next)
			ids=[GradedRemeshInsertPoint!(X,T,pm[1];MoveVertex=true) for pm in Line]
			append!(Apex,[pm[1] for (pm,i) in zip(Line,ids) if i>0]); append!(Fixed,ids[ids.>0])
			push!(RowLines[li],[pm[1] for pm in Line])   #all of them: step 3c adds any that could not be inserted here
		end
		Lines=Next
	end
	#The front points are held fixed too: CGAL protects the front edges from being split or collapsed,
	#but without this it can still collapse an inner edge from a front point onto a fixed apex point,
	#which re-routes the front through that apex (moving the front by up to ~0.7hf).
	append!(Fixed,[i for L in Loops for i in L])

	#3. CGAL graded remeshing with the front and the apex points held fixed
	Pin=[collect(1:length(X)) permutedims(reduce(hcat,X))]
	Tin=permutedims(reduce(hcat,T))
	(P,Tout)=GradedRemeshRunCGAL(GradedRemesher,Pin,Tin,h,hf,Fixed;growth=growth,ProtectFront=true,
	                             band=Rows*sqrt(3)/2*hf)

	#3b. CGAL keeps the front edges and the apex points, but not the edges between them, so a few front
	#    edges' triangles can end up sharing an inner vertex. Give each its own (the front is not touched).
	(P,Tout,NewApex)=GradedRemeshOwnRimVertices(P,Tout)
	append!(Apex,NewApex)

	#3c. Rows > 1: the band between the front and the last line of row points is rebuilt by hand, row by row, as a
	#    strip of triangles between each line and the next (GradedRemeshStructuredBand): the lines are held like the
	#    front (pseudo tip-lines), so every row, not only the tip row, is a strip of staggered near-equilateral
	#    triangles. CGAL's mesh is kept inside the last line. Where that is not possible (a line that stops at a narrow
	#    waist, a line left out near a small angle in the second pass of step 6, a CGAL mesh that does not end exactly on
	#    the last line) the band is left as CGAL made it.
	if Rows>1 && AvoidRowsNear===nothing
		(P,Tout,BandResult)=GradedRemeshStructuredBand(P,Tout,RowLines,hf,Rows,X0,N0,R)
		get(ENV,"GRADEDREMESH_DEBUG","")=="1" && println("GradedRemesh step 3c: ",BandResult)   #(GRADEDREMESH_DEBUG=1: why a band was not rebuilt)
	end

	#4. Every vertex that is not on the front and not an apex point goes onto the smooth surface
	Keep=falses(size(P,1))
	for L in GradedRemeshBorderLoops(Tout), i in L; Keep[i]=true; end
	for p in Apex   #the apex points come back unmoved (to the 13 digits of the .off files); new ones are in place
		d=vec(sum((P[:,2:4].-p').^2,dims=2)); j=argmin(d)
		d[j]<1e-16 && (Keep[j]=true)
	end
	#   A point is moved by at most a third of its shortest edge (on a well resolved smooth surface the move is far
	#   smaller; a big one means the fit is not to be trusted there, e.g. across a sharp crease), and moves that
	#   make triangles cross are undone.
	Short=fill(Inf,size(P,1))
	for t in eachrow(Tout), k=1:3
		l=norm(P[t[k],2:4]-P[t[mod1(k+1,3)],2:4]); Short[t[k]]=min(Short[t[k]],l); Short[t[mod1(k+1,3)]]=min(Short[t[mod1(k+1,3)]],l)
	end
	Old=copy(P)
	#   (On a flat crack, every point in one plane, the fitted surface is that plane: nothing would move, so the
	#   projection and its crossing checks, ~0.3s on 500 triangles, are skipped.)
	Flat=GradedRemeshIsFlat(X0)
	for i in (Flat ? Int[] : findall(.!Keep))
		q=GradedRemeshMLSProject(P[i,2:4],X0,N0,R)
		norm(q-P[i,2:4])<=Short[i]/3 && (P[i,2:4]=q)
	end
	for round=1:(Flat ? 0 : 10)
		Xv=[P[i,2:4] for i=1:size(P,1)]; Tv=[Tout[i,:] for i=1:size(Tout,1)]
		Pairs=CrossingPairs(Xv,Tv); isempty(Pairs) && break
		for (a,b) in Pairs, v in [Tv[a];Tv[b]]; P[v,2:4]=Old[v,2:4]; end
	end
	#Whatever still crosses (CGAL can leave crossings on a rough or sharply creased input) is peeled away
	if !isempty(CrossingPairs([P[i,2:4] for i=1:size(P,1)],[Tout[i,:] for i=1:size(Tout,1)]))
		(~,~,~,Tout,P,~,~)=CleanEdgeTris(P,Tout)
	end

	#4b. Rows > 1: the triangles of each further row tidied with CleanEdgeTris and IsosceliseEdgeTris, as the rim
	#    triangles are in step 5, by treating the line of apex points of the row before as the front
	#    (GradedRemeshCleanInnerRow). The line itself is never changed, so the rows stitch back exactly.
	#    Only a row with a thin triangle (an angle below TidyAngle) is tidied: on a good row the tidy-up changes
	#    nothing and costs 1-3 s. The tidied mesh is kept only when it has no hard defect the mesh did not have
	#    (a pinched front, a triangle with three front edges, ...: GradedRemeshCleanInnerRow checks only that its
	#    line is unchanged) and the triangles it made are no worse than those it replaced (GradedRemeshTidyVerdict).
	NLoops=length(Loops)
	for row=1:Rows-1
		GradedRemeshRowSmallestAngle(P,Tout,row)<TidyAngle || continue
		Tidied=try
			GradedRemeshCleanInnerRow(P,Tout,row)
		catch err
			err isa InterruptException && rethrow()
			nothing
		end
		GradedRemeshTidyVerdict(P,Tout,Tidied,hf;FrontLoops=NLoops)=="kept" && ((P,Tout)=Tidied)
	end

	#5. Rim triangles made isosceles where step 3b or 4 left them a little off, and thin triangles left by 3b
	#   tidied up (IsosceliseEdgeTris: the front is not changed)
	(P1,P2,P3)=CreateP1P2P3(Tout,P)
	(FaceNormalVector,MidPoint)=CreateFaceNormalAndMidPoint(P,Tout)
	(~,~,~,Tout,P,~,~)=IsosceliseEdgeTris(MidPoint,P1,P2,P3,Tout,P,FaceNormalVector)

	#5b. Rows > 1: the seam between the last row and the graded inside (the triangles behind the last line of row
	#    points) tidied in the same way and by the same rules as a row in step 4b.
	if Rows>1 && GradedRemeshRowSmallestAngle(P,Tout,Rows)<TidyAngle
		Tidied=try
			GradedRemeshCleanInnerRow(P,Tout,Rows)
		catch err
			err isa InterruptException && rethrow()
			nothing
		end
		GradedRemeshTidyVerdict(P,Tout,Tidied,hf;FrontLoops=NLoops)=="kept" && ((P,Tout)=Tidied)
	end

	#6. Checks of the result (GradedMeshDefects): one manifold sheet with as many front loops as the input, no
	#   pinched front point, no triangle with three front edges, no crossing or folded triangles, no zero-area
	#   triangle, smallest angle >= 10 degrees. With Rows > 1:
	#   - a mesh whose only defect is small angles is made again (once) WITHOUT the row points 2..Rows within
	#     (Rows+1)hf of each small angle: where the rows have no room (a narrow waist, a sharp concave corner, a
	#     cluster of short front edges) the construction there is the tip row alone, as with Rows = 1, and the rows
	#     are kept everywhere else;
	#   - a mesh that still has a defect is made again with Rows = 1 (the construction before Rows was added), and
	#     the better of the meshes is returned (fewer hard defects, then the larger smallest angle).
	#   With Rows = 1 the defects are only reported.
	Defects=GradedMeshDefects(P,Tout,hf;FrontLoops=NLoops)
	isempty(Defects) && return P,Tout
	if Rows>1
		Tries=[(P,Tout,Defects)]
		if AvoidRowsNear===nothing && all(d->occursin("smallest angle",d),Defects)
			Spots=GradedRemeshSmallAngleSpots(P,Tout,10.0)
			println("GradedRemesh: Rows = $Rows gave ",join(Defects,", "),"; made again without the rows 2-$Rows near the ",
			        length(Spots)," small angles")
			(P2,T2)=GradedRemesh(Points0,Triangles0,h,hf,GradedRemesher;growth,FrontCleanup,Rows,TidyAngle,HoldCorners,PinRows,AvoidRowsNear=Spots)
			D2=GradedMeshDefects(P2,T2,hf;FrontLoops=NLoops)
			isempty(D2) && return P2,T2
			push!(Tries,(P2,T2,D2))
		end
		if AvoidRowsNear===nothing
			println("GradedRemesh: Rows = $Rows gave ",join(Tries[end][3],", "),"; made again with Rows = 1")
			(P1,T1)=GradedRemesh(Points0,Triangles0,h,hf,GradedRemesher;growth,FrontCleanup,Rows=1,TidyAngle,HoldCorners)
			push!(Tries,(P1,T1,GradedMeshDefects(P1,T1,hf;FrontLoops=NLoops)))
			Score(t)=(count(d->!occursin("smallest angle",d),t[3]),-GradedRemeshSmallestAngle(t[1],t[2]))
			(P,Tout,Defects)=Tries[argmin(Score.(Tries))]
			isempty(Defects) || println("GradedRemesh: the best mesh made has ",join(Defects,", "))
		end
		return P,Tout
	end
	println("GradedRemesh: the mesh has ",join(Defects,", "))
	return P,Tout
end

# Every front edge gets a triangle with an inner vertex of its own (what StressIntensity3D needs, and
# what CleanEdgeTris + IsosceliseEdgeTris would otherwise make by merging the triangles and dropping
# the front point between them). Two cases are repaired, without changing any front point or edge:
#  - a triangle with two front edges (a sharp tip of the front): each front edge gets a new vertex;
#  - front edges whose triangles share an inner vertex: all but the most regular get a new vertex.
# A new vertex goes on the perpendicular bisector of its front edge, inside the triangle, at the height
# (up to the equilateral one) that gives the new triangles the largest smallest angle.
# Returns the points, triangles and the new vertices.
function GradedRemeshOwnRimVertices(P,T)
	X=[Vector(r) for r in eachrow(P[:,2:4])]; T=[Vector(r) for r in eachrow(T)]
	cnt=Dict{Tuple{Int,Int},Int}()
	for t in T, k=1:3; e=minmax(t[k],t[mod1(k+1,3)]); cnt[e]=get(cnt,e,0)+1; end
	Front(x,y)=cnt[minmax(x,y)]==1
	New=Vector{Vector{Float64}}()
	Nrm(p,q,r)=cross(q-p,r-p)
	MinAngle(p,q,r)=minimum(acosd(clamp(dot(u,v)/(norm(u)*norm(v)),-1,1)) for (u,v) in ((q-p,r-p),(p-q,r-q),(p-r,q-r)))
	#candidate points for front edge a→b inside triangle (a,b,c): on the bisector, up to the equilateral
	#height and up to 0.9 of the way to the triangle's far side
	function Candidates(a,b,c)
		e=X[b]-X[a]; L=norm(e); u=e/L; mid=(X[a]+X[b])/2
		w=X[c]-mid; m=normalize(w-dot(w,u)*u)
		cx=dot(w,u); cy=dot(w,m)
		sb=cx<L/2 ? (L/2)/(L/2-cx) : Inf; sa=cx>-L/2 ? (L/2)/(cx+L/2) : Inf
		Hmax=min(sqrt(3)/2*L,0.9*cy*min(sb<=1 ? sb : Inf, sa<=1 ? sa : Inf))
		return [mid+f*Hmax*m for f in range(0.15,1.0,length=12)]
	end
	#best layout: the candidate(s) whose triangles keep the orientation and have the largest smallest angle
	function Best(cands,tris,n0)
		best=-Inf; arg=nothing
		for q in cands
			pos(v)=v isa Int ? X[v] : q[v.k]
			all(dot(Nrm(pos.(t)...),n0)>0 for t in tris) || continue
			a=minimum(MinAngle(pos.(t)...) for t in tris)
			a>best && (best=a; arg=q)
		end
		return arg
	end
	Add!(q)=(push!(X,q); push!(New,q); length(X))
	#1. tips of the front: triangle a→b→d with front edges a→b and b→d
	for i in 1:length(T)
		t=T[i]; k=findfirst(k->Front(t[k],t[mod1(k+1,3)]) && Front(t[mod1(k+1,3)],t[mod1(k+2,3)]),1:3)
		(k===nothing || Front(t[mod1(k+2,3)],t[k])) && continue      #no tip, or a lone triangle
		a,b,d=t[k],t[mod1(k+1,3)],t[mod1(k+2,3)]
		q1,q2=(k=1,),(k=2,)                                            #placeholders for the new vertices
		Tri=[(a,b,q1),(b,d,q2),(b,q2,q1),(q1,q2,d),(a,q1,d)]
		q=Best([(c1,c2) for c1 in Candidates(a,b,d) for c2 in Candidates(b,d,a)],Tri,Nrm(X[a],X[b],X[d]))
		q===nothing && continue
		j1=Add!(q[1]); j2=Add!(q[2]); Id(v)=v===q1 ? j1 : v===q2 ? j2 : v
		T[i]=[Id(v) for v in Tri[1]]
		for tr in Tri[2:end]; push!(T,[Id(v) for v in tr]); end
	end
	#2. front edges whose triangles share an inner vertex
	Rim=Dict{Int,Vector{Tuple{Int,Int,Int}}}()          #inner vertex => (triangle, a, b), a→b as in the triangle
	for (i,t) in enumerate(T), k=1:3
		a,b,c=t[k],t[mod1(k+1,3)],t[mod1(k+2,3)]
		haskey(cnt,minmax(a,b)) && Front(a,b) && push!(get!(Rim,c,Tuple{Int,Int,Int}[]),(i,a,b))
	end
	for (c,R) in Rim
		length(R)>1 || continue
		Q(r)=(L=norm(X[r[3]]-X[r[2]]); abs(norm(X[c]-X[r[2]])-L)+abs(norm(X[c]-X[r[3]])-L))
		for (i,a,b) in R[sortperm(Q.(R))][2:end]                     #keep the most regular, split the others
			q1=(k=1,)
			q=Best([(p,) for p in Candidates(a,b,c)],[(a,b,q1),(b,c,q1),(c,a,q1)],Nrm(X[a],X[b],X[c]))
			q===nothing && continue
			j=Add!(q[1])
			T[i]=[a,b,j]; push!(T,[b,c,j]); push!(T,[c,a,j])
		end
	end
	Pout=[collect(1:length(X)) permutedims(reduce(hcat,X))]
	return Pout,permutedims(reduce(hcat,T)),New
end

# Front points (vertex numbers) that FrontCleanup must keep where they are. A point is "smooth" when
# the front turns by less than MaxTurn degrees there and both its front edges are at most 2.5hf. Along
# each run of smooth points, points are kept at least 0.75hf apart (walking along the front, so the
# bunched points of a run are thinned out, never all dropped). A front that has not propagated since
# the last GradedRemesh is such a run, so it keeps its points exactly (even as h grows, when every other
# one is kept). Points from AdvancingFrontCGAL that zigzag, and the points that are thinned out, are
# not kept, and the clean-up evens them out as before. A corner of a front that is already spaced at ~hf (both front
# edges 0.5-2.5hf, a turn below MaxCorner degrees) at the END of a smooth run (its two neighbours on one side smooth:
# e.g. where a propagating stretch meets one held at a stress barrier) is held as well: the clean-up at h moved or
# dropped such corners, and the front then lost area or crossed itself (FluidFracture2D stress-barrier re-meshes).
# Turns with no smooth run next to them (a zigzag of new points) are not held. MaxCorner=0: no corner is held.
function GradedRemeshGoodFrontPoints(X,Triangles,hf;MaxTurn=30.0,MaxCorner=90.0)
	Keep=Int[]
	for L in GradedRemeshBorderLoops(Triangles)
		n=length(L); n<4 && continue
		P(k)=X[L[mod1(k,n)],:]
		Smooth=falses(n); Corner=falses(n)
		for k=1:n
			e1=P(k)-P(k-1); e2=P(k+1)-P(k); l1=norm(e1); l2=norm(e2)
			(0<l1<=2.5hf && 0<l2<=2.5hf) || continue
			Turn=acosd(clamp(dot(e1,e2)/(l1*l2),-1,1))
			Smooth[k]=Turn<MaxTurn
			Corner[k]=!Smooth[k] && Turn<MaxCorner && min(l1,l2)>=0.5hf     #a corner of an ~hf-spaced front
		end
		#a corner is held at the end of a smooth run (two smooth points next to it on one side), not in a zigzag
		Smooth=[Smooth[k] || (Corner[k] && ((Smooth[mod1(k-1,n)] && Smooth[mod1(k-2,n)]) ||
		                                    (Smooth[mod1(k+1,n)] && Smooth[mod1(k+2,n)]))) for k=1:n]
		any(Smooth) || continue
		s0=all(Smooth) ? 1 : findfirst(k->!Smooth[k],1:n)        #start the walk at the start of a run
		#kept points are at least 0.75hf apart, also across a short stretch that is not smooth and where the
		#loop closes (two held points closer than that would leave a front edge no remeshing can lengthen)
		Last=nothing; First=nothing
		for m=0:n-1
			k=mod1(s0+m,n)
			Smooth[k] || continue
			(Last===nothing || norm(P(k)-Last)>=0.75hf) || continue
			(First!==nothing && norm(P(k)-First)<0.75hf) && continue
			push!(Keep,L[k]); Last=P(k); First===nothing && (First=P(k))
		end
	end
	return unique(Keep)          #a point where the front touches itself is in two loops
end

# Collapses front edges shorter than tol: the end that is not held (not at one of the rows of KeepX) is
# merged into the other end. Only where it is safe: the two ends share no neighbour other than the third
# point of the triangle on that edge, so the mesh stays manifold, and no triangle flips over.
# Returns points (with the number column) and triangles, numbered afresh.
function GradedRemeshCollapseShortFront(Points,Triangles,KeepX,tol)
	X=[Vector{Float64}(r) for r in eachrow(Points[:,2:4])]; T=[Vector{Int}(r) for r in eachrow(Triangles)]
	Held=falses(length(X))
	if !isempty(KeepX)
		sc=maximum(norm(x) for x in X)+tol
		for i in eachindex(X); Held[i]=minimum(norm(X[i]-collect(r)) for r in eachrow(KeepX))<=1e-9*sc; end
	end
	Nrm(t)=cross(X[t[2]]-X[t[1]],X[t[3]]-X[t[1]])
	changed=true
	while changed
		changed=false
		cnt=Dict{Tuple{Int,Int},Int}()
		for t in T, k=1:3; e=minmax(t[k],t[mod1(k+1,3)]); cnt[e]=get(cnt,e,0)+1; end
		Front=[(e,norm(X[e[1]]-X[e[2]])) for (e,n) in cnt if n==1]
		sort!(Front,by=last)
		for (e,L) in Front
			L<tol || break
			(a,b)=e
			Held[a]&&Held[b] && continue
			Held[a] && ((a,b)=(b,a))                                #b is kept, a goes
			ta=findall(t->a in t,T); tab=findall(t->(a in t)&&(b in t),T)
			length(tab)==1 || continue
			Na=Set(v for i in ta for v in T[i] if v!=a); Nb=Set(v for t in T if b in t for v in t if v!=b)
			length(setdiff(intersect(Na,Nb),[b]))==1 || continue   #link condition: only the third point is shared
			ok=all(begin t2=replace(T[i],a=>b); dot(Nrm(t2),Nrm(T[i]))>0 end for i in setdiff(ta,tab))
			ok || continue
			for i in setdiff(ta,tab); T[i]=replace(T[i],a=>b); end
			deleteat!(T,tab[1]); changed=true
			break
		end
	end
	Used=sort(unique(reduce(vcat,T))); New=Dict(v=>k for (k,v) in enumerate(Used))
	Pout=[collect(1:length(Used)) permutedims(reduce(hcat,X[Used]))]
	Tout=permutedims(reduce(hcat,[[New[v] for v in t] for t in T]))
	return Pout,Tout
end

# Run the CGAL step in a temporary folder: mesh in, mesh out
function GradedRemeshRunCGAL(GradedRemesher,Points,Triangles,h,hf,Fixed;growth=1.3,ProtectFront=true,
                             band=0.0,smooth=10)
	Dir=mktempdir()
	(P,T)=cd(Dir) do
		f=OFFExport(Points,Triangles,size(Triangles,1),size(Points,1),"GradedRemeshIn")
		fx=""
		if !isempty(Fixed)
			fx=joinpath(Dir,"GradedRemeshFixed.txt")
			open(io->foreach(i->println(io,i),Fixed),fx,"w")
		end
		OFFReader(GradedRemesher(f,h,hf;growth=growth,ProtectFront=ProtectFront,FixedVerticesTxt=fx,
		                         band=band,smooth=smooth))
	end
	#Windows can briefly lock files in the temp folder (antivirus etc.): retry, and never stop the run for a failed clean-up
	for attempt in 1:5
		try
			rm(Dir;recursive=true,force=true)
			break
		catch
			attempt==5 ? @warn("Could not delete temp folder $Dir (left in place)") : sleep(0.5)
		end
	end
	return P,T
end

# Front loops: ordered vertex numbers along the mesh border, one vector per loop (no repeat of
# the first point). Each front edge is followed in the direction it has in its own triangle, so
# every loop runs the same way round as the triangles, and a "pinch" vertex where two parts of
# the front touch (four front edges) is handled: each pass through it is a separate visit.
# Rows > 1 (step 4b): tidy the triangles just behind the k-th line of apex points (k = 1 the tip row's apex line)
# with CleanEdgeTris and IsosceliseEdgeTris, the tools that tidy the rim triangles at the front. The vertices are
# ringed by their number of edges from the front (front 0, the tip row's apex points 1, ...); the triangles with no
# vertex nearer the front than ring k form a submesh whose border is line k, and its rim triangles are row k+1.
# That submesh goes through CleanEdgeTris and then IsosceliseEdgeTris, and is stitched back (by position) to the
# triangles outside line k, which are not touched. Line k must come back unchanged: if CleanEdgeTris changed it
# (it can peel rim triangles off or collapse them, dropping line points), IsosceliseEdgeTris alone is used (it never
# moves or removes a front point); if that changes it as well, or either fails, the mesh is left as it was.
function GradedRemeshCleanInnerRow(P,Tout,k)
	n=size(P,1)
	Row=Dict(Int(P[i,1])=>i for i=1:n)
	T=[[Row[v] for v in Tout[i,:]] for i=1:size(Tout,1)]
	nb=[Int[] for i=1:n]
	for t in T, j=1:3; push!(nb[t[j]],t[mod1(j+1,3)]); push!(nb[t[mod1(j+1,3)]],t[j]); end
	cnt=Dict{Tuple{Int,Int},Int}()
	for t in T, j=1:3; e=minmax(t[j],t[mod1(j+1,3)]); cnt[e]=get(cnt,e,0)+1; end
	ring=fill(typemax(Int),n); queue=unique([v for (e,c) in cnt if c==1 for v in e])
	ring[queue].=0
	while !isempty(queue)
		v=popfirst!(queue)
		for w in nb[v]; ring[w]==typemax(Int) && (ring[w]=ring[v]+1; push!(queue,w)); end
	end
	inner=[t for t in T if minimum(ring[t])>=k]; outer=[t for t in T if minimum(ring[t])<k]
	(isempty(inner) || isempty(outer)) && return P,Tout
	used=sort(unique(vcat(inner...))); local_index=Dict(v=>i for (i,v) in enumerate(used))
	Psub=[collect(1:length(used)) P[used,2:4]]
	Tsub=reduce(vcat,[permutedims([local_index[v] for v in t]) for t in inner])
	key(x)=Tuple(round.(Float64.(x);digits=10))
	function border(Pm,Tm)        #border edges of a submesh as position pairs
		R=Dict(Int(Pm[i,1])=>i for i=1:size(Pm,1)); cnt=Dict{Tuple{Int,Int},Int}()
		for t in eachrow(Tm), j=1:3; e=minmax(R[t[j]],R[t[mod1(j+1,3)]]); cnt[e]=get(cnt,e,0)+1; end
		Set(Set([key(Pm[a,2:4]),key(Pm[b,2:4])]) for ((a,b),c) in cnt if c==1)
	end
	line=border(Psub,Tsub)
	isosceles(Pm,Tm)=begin
		(P1,P2,P3)=CreateP1P2P3(Tm,Pm); (N,M)=CreateFaceNormalAndMidPoint(Pm,Tm)
		(~,~,~,Tn,Pn,~,~)=IsosceliseEdgeTris(M,P1,P2,P3,Tm,Pm,N); (Pn,Tn)
	end
	result=nothing
	try
		(~,~,~,Tc,Pc,~,~)=CleanEdgeTris(Psub,Tsub)
		border(Pc,Tc)==line || ((Pc,Tc)=(Psub,Tsub))
		(Pi,Ti)=isosceles(Pc,Tc)
		border(Pi,Ti)==line && (result=(Pi,Ti))
	catch err
		err isa InterruptException && rethrow()
		@warn "GradedRemesh: row $(k+1) not tidied (CleanEdgeTris / IsosceliseEdgeTris failed: $(sprint(showerror,err)))"
	end
	result===nothing && return P,Tout
	(Pi,Ti)=result
	#stitch: the outer triangles keep their vertices; the submesh's line-k vertices are found by position
	keep=sort(unique(vcat(outer...))); X=[P[v,2:4] for v in keep]; index=Dict(v=>i for (i,v) in enumerate(keep))
	at=Dict(key(P[v,2:4])=>index[v] for v in keep)
	Ri=Dict(Int(Pi[i,1])=>i for i=1:size(Pi,1)); map_sub=Dict{Int,Int}()
	for i=1:size(Pi,1)
		kx=key(Pi[i,2:4])
		if haskey(at,kx); map_sub[i]=at[kx] else push!(X,Pi[i,2:4]); map_sub[i]=length(X) end
	end
	Tn=vcat([[index[v] for v in t] for t in outer],[[map_sub[Ri[v]] for v in t] for t in eachrow(Ti)])
	Pn=[collect(1:length(X)) reduce(vcat,permutedims.(X))]
	return Pn,reduce(vcat,permutedims.(Tn))
end

function GradedRemeshBorderLoops(Triangles)
	cnt=Dict{Tuple{Int,Int},Int}()
	for t in eachrow(Triangles), (a,b) in ((t[1],t[2]),(t[2],t[3]),(t[3],t[1]))
		k=minmax(a,b); cnt[k]=get(cnt,k,0)+1
	end
	Out=Dict{Int,Vector{Int}}()                     #front edges a→b, as in their triangle
	for t in eachrow(Triangles), (a,b) in ((t[1],t[2]),(t[2],t[3]),(t[3],t[1]))
		cnt[minmax(a,b)]==1 && push!(get!(Out,a,Int[]),b)
	end
	Loops=Vector{Vector{Int}}()
	for s in sort(collect(keys(Out)))
		while !isempty(Out[s])
			L=[s]; v=s
			while true
				nxt=get(Out,v,Int[])
				isempty(nxt) && error("GradedRemesh: the mesh border is not a closed loop (are the triangles consistently oriented?)")
				w=popfirst!(nxt)
				w==s && break
				push!(L,w); v=w
			end
			push!(Loops,L)
		end
	end
	return Loops
end

# Points every `per`-th of the way along a closed centripetal Catmull-Rom spline through the
# rows of X (in order). The spline goes through every point of X and does not overshoot or
# loop at uneven spacing. Segment k (X[k]→X[k+1]) is rows (k-1)*per+1 : k*per+1 (wrapping).
function GradedRemeshClosedSpline(X;per=40)
	n=size(X,1); S=Matrix{Float64}(undef,n*per,3); k=0
	P(i)=X[mod1(i,n),:]
	for i=1:n
		p0,p1,p2,p3=P(i-1),P(i),P(i+1),P(i+2)
		t0=0.0; t1=t0+norm(p1-p0)^0.5; t2=t1+norm(p2-p1)^0.5; t3=t2+norm(p3-p2)^0.5
		for t in range(t1,t2,length=per+1)[1:end-1]
			A1=(t1-t)/(t1-t0)*p0+(t-t0)/(t1-t0)*p1
			A2=(t2-t)/(t2-t1)*p1+(t-t1)/(t2-t1)*p2
			A3=(t3-t)/(t3-t2)*p2+(t-t2)/(t3-t2)*p3
			B1=(t2-t)/(t2-t0)*A1+(t-t0)/(t2-t0)*A2
			B2=(t3-t)/(t3-t1)*A2+(t-t1)/(t3-t1)*A3
			k+=1; S[k,:]=(t2-t)/(t2-t1)*B1+(t-t1)/(t2-t1)*B2
		end
	end
	return S
end

# New front points every ~hf along the spline. Each original front edge a→b is cut into
# n=round(arc length/hf) equal pieces, and the triangle that owned a→b becomes a fan onto the new
# points (CGAL tidies the fans up). Returns points and triangles as vectors, and the front loops.
function GradedRemeshResampleFront(X0,Triangles,hf;per=40)
	X=[Vector(r) for r in eachrow(X0)]; T=[Vector(r) for r in eachrow(Triangles)]
	Loops=GradedRemeshBorderLoops(Triangles); NewLoops=Vector{Vector{Int}}()
	for L in Loops
		S=GradedRemeshClosedSpline(X0[L,:];per=per); m=length(L)
		NewL=Int[]
		for k=1:m
			a=L[k]; b=L[mod1(k+1,m)]
			push!(NewL,a)
			seg=S[[((k-1)*per+1):(k*per); mod1(k*per+1,size(S,1))],:]
			s=[0.0; cumsum(norm.(eachrow(diff(seg,dims=1))))]
			n=max(1,round(Int,s[end]/hf))
			n==1 && continue
			ids=Int[]
			for v in range(0,s[end],length=n+1)[2:end-1]
				j=clamp(searchsortedlast(s,v),1,length(s)-1); t=(v-s[j])/(s[j+1]-s[j])
				push!(X,seg[j,:]+t*(seg[j+1,:]-seg[j,:])); push!(ids,length(X))
			end
			append!(NewL,ids)
			#the triangle with edge a→b becomes a fan a,ids...,b onto its third vertex
			ti=findfirst(t->(a in t)&&(b in t),T); t=T[ti]
			c=first(setdiff(t,[a,b]))
			chain=[a;ids;b]
			i=findfirst(==(a),t)
			deleteat!(T,ti)
			#keep the triangle's orientation: its edge runs a→b or b→a
			append!(T, t[mod1(i+1,3)]==b ? [[chain[q],chain[q+1],c] for q=1:length(chain)-1] :
			                               [[chain[q+1],chain[q],c] for q=1:length(chain)-1])
		end
		push!(NewLoops,NewL)
	end
	return X,T,NewLoops
end

# Make p a vertex of the mesh, keeping the orientation: the triangle p lies over is split into three or,
# when p is (nearly) on one of its inner edges, the two triangles on that edge are split into two each.
# p is only inserted where that cannot fold the mesh: it must lie over the triangle (not beyond the front
# or past a fold), and every new triangle must face the same way as the one it came from. When p is (nearly) on an
# inner vertex and MoveVertex (Rows > 1), that vertex is moved to p instead (if no triangle round it turns over) and
# its number returned.
# Otherwise nothing is changed and 0 is returned (else the new vertex number).
function GradedRemeshInsertPoint!(X,T,p;MoveVertex=false)
	best=Inf; bi=0; bw=zeros(3)
	for (k,t) in enumerate(T)
		a,b,c=X[t[1]],X[t[2]],X[t[3]]
		n=cross(b-a,c-a); A2=norm(n); A2<eps() && continue; n/=A2
		q=p-dot(p-a,n)*n
		u=dot(cross(c-b,q-b),n)/A2; v=dot(cross(a-c,q-c),n)/A2; w=1-u-v
		score=abs(dot(p-a,n))+max(0,-min(u,v,w))*sqrt(A2)   #off the plane + outside the triangle
		score<best && (best=score; bi=k; bw=[u,v,w])
	end
	bi==0 && return 0
	t=T[bi]
	nt=cross(X[t[2]]-X[t[1]],X[t[3]]-X[t[1]])
	ε=0.05
	#close to a vertex of it (a split would leave thin or turned triangles): move that inner vertex to p instead
	if MoveVertex && maximum(bw)>0.8 && minimum(bw)>-ε
		v=t[argmax(bw)]
		Inc=[k for k in eachindex(T) if v in T[k]]
		cnt=Dict{Tuple{Int,Int},Int}()
		for k in Inc, j=1:3; e=minmax(T[k][j],T[k][mod1(j+1,3)]); cnt[e]=get(cnt,e,0)+1; end
		if !any(c==1 && v in e for (e,c) in cnt)          #not a front point
			Nold=[cross(X[T[k][2]]-X[T[k][1]],X[T[k][3]]-X[T[k][1]]) for k in Inc]
			old=X[v]; X[v]=p
			all(dot(cross(X[T[k][2]]-X[T[k][1]],X[T[k][3]]-X[T[k][1]]),n0)>0 for (k,n0) in zip(Inc,Nold)) && return v
			X[v]=old
		end
	end
	if minimum(bw)>=ε                                     #well inside: split into three
		new=[[t[1],t[2],0],[t[2],t[3],0],[t[3],t[1],0]]
		olds=[bi]; refs=[(nt,t[1]) for k=1:3]
	elseif minimum(bw)>-ε && count(>=(ε),bw)==2          #on (or just past) an edge: split the two triangles on it
		z=argmin(bw); x,y=t[mod1(z+1,3)],t[mod1(z+2,3)]   #edge x→y, opposite t[z]
		o=findfirst(s->s!=bi && any(s2->s2==(y,x),((T[s][1],T[s][2]),(T[s][2],T[s][3]),(T[s][3],T[s][1]))),eachindex(T))
		o===nothing && return 0                            #a front edge: leave it
		to=T[o]; w=first(setdiff(to,(x,y))); no=cross(X[to[2]]-X[to[1]],X[to[3]]-X[to[1]])
		new=[[t[z],x,0],[t[z],0,y],[w,y,0],[w,0,x]]
		olds=[bi,o]; refs=[(nt,t[1]),(nt,t[1]),(no,to[1]),(no,to[1])]
	else
		return 0                                           #not over the mesh
	end
	#no fold: each new triangle, with p dropped onto the plane of the triangle it came from (p itself sits on the
	#curved surface, a little off that plane), faces the same way as that triangle; and the real new triangles (p
	#where it is) do not turn by more than 90° from it (on a sharp bend p can sit far off the plane)
	R(v)=v==0 ? p : X[v]
	for (s,(r,v0)) in zip(new,refs)
		r=normalize(r); q=p-dot(p-X[v0],r)*r
		P(v)=v==0 ? q : X[v]
		dot(cross(P(s[2])-P(s[1]),P(s[3])-P(s[1])),r)>0 || return 0
		dot(cross(R(s[2])-R(s[1]),R(s[3])-R(s[1])),r)>0 || return 0
	end
	#and no new triangle folds (>90°) against another, or against the triangle next to it across its outer edge
	Nn=[cross(R(s[2])-R(s[1]),R(s[3])-R(s[1])) for s in new]
	for a=1:length(new), b=a+1:length(new); dot(Nn[a],Nn[b])>0 || return 0; end
	for (s,nn) in zip(new,Nn), k=1:3
		x,y=s[k],s[mod1(k+1,3)]; (x==0 || y==0) && continue
		for (m,u) in enumerate(T)
			m in olds && continue
			any(u[kk]==y && u[mod1(kk+1,3)]==x for kk=1:3) || continue
			dot(nn,cross(X[u[2]]-X[u[1]],X[u[3]]-X[u[1]]))>0 || return 0
		end
	end
	push!(X,p); j=length(X)
	deleteat!(T,sort(olds)); append!(T,[[v==0 ? j : v for v in s] for s in new])
	return j
end

# Area-weighted vertex normals (follow the triangles' orientation)
function GradedRemeshVertexNormals(X,Triangles)
	N=zeros(size(X))
	for t in eachrow(Triangles)
		fn=cross(X[t[2],:]-X[t[1],:],X[t[3],:]-X[t[1],:])
		for j in t; N[j,:]+=fn; end
	end
	return N./max.(sqrt.(sum(N.^2,dims=2)),eps())
end

function GradedRemeshMeanEdgeLength(X,Triangles)
	mean(norm(X[t[i],:]-X[t[mod1(i+1,3)],:]) for t in eachrow(Triangles) for i=1:3)
end

# Smooth surface normal at p: Gaussian-weighted average of the vertex normals within ~R
function GradedRemeshSurfaceNormal(p,X,N,R)
	d=vec(sqrt.(sum((X.-p').^2,dims=2)))
	w=exp.(-(d./(0.5R)).^2)
	return normalize(vec(sum(N.*w,dims=1)))
end

# Moving least squares: fit a quadric height function z(u,v) to the vertices X near p (in the
# local frame of the surface normal), weighted by distance, and move p onto it.
# A flat set of points gives a plane, so p does not move on a flat crack.
function GradedRemeshMLSProject(p,X,N,R)
	d=vec(sqrt.(sum((X.-p').^2,dims=2)))
	I=findall(d.<R)
	length(I)<8 && (I=partialsortperm(d,1:min(12,length(d))))
	w=exp.(-(d[I]./(0.5R)).^2)
	n=normalize(vec(sum(N[I,:].*w,dims=1)))
	e1=normalize(abs(n[1])<0.9 ? cross(n,[1.0,0,0]) : cross(n,[0,1.0,0])); e2=cross(n,e1)
	Q=X[I,:].-p'
	u=Q*e1; v=Q*e2; z=Q*n
	A=[ones(length(I)) u v u.^2 u.*v v.^2]
	#too few or badly spread points for a quadric (a near-flat strip, a few points in a line): a plane, else no move
	for cols in (1:6,1:3)
		M=A[:,cols]'*(w.*A[:,cols])
		(all(isfinite,M) && rank(M;rtol=1e-10)==length(cols)) || continue
		c=M\(A[:,cols]'*(w.*z))
		return all(isfinite,c) ? p+c[1]*n : p
	end
	return p
end

# Rows > 1 (step 2b): the next line of fixed points of the rows. From the previous line `Line` ((point, inward
# direction) pairs in order round the loop): the apex point of each of its segments (equilateral height, at most
# that of a 1.5hf segment, inward: this gives the stagger and the direction), moved to exactly `Depth` from the front
# polyline `Front` (straight-line distance to its nearest point, on the crack surface: MLS fit X0,N0,R), three passes
# of smoothing along the line each followed by the move back to `Depth`. One point per segment of the line before
# is kept (the stagger of a strip of equilateral triangles), with the closest points merged and points added in wide
# gaps only where the spacing has drifted outside 0.6hf-1.6hf (tight bends). A point nearer another part of the front than 0.85 Depth, or not in front of its own
# stretch of front (a narrow waist where two parts of the front face each other), is left out: CGAL fills the gap.
# Returns the new line ((point, direction) pairs), or nothing when it is shorter than 4hf or not finite.
function GradedRemeshRowLineAtDepth(Line,Front,Depth,hf,X0,N0,R)
	n=length(Line)
	function Foot(p)                          #nearest point of the closed front polyline
		# feet within 1e-9 (relative) of the nearest are a tie and are averaged: a staggered row point lies on the
		# bisector of a front vertex, both segments are then equally near and round-off picked one (the mesh changed
		# with a rotation, the loop's start vertex or 1e-12 noise)
		best=Inf; feet=Vector{Vector{Float64}}()
		for k in eachindex(Front)
			a=Front[k]; b=Front[mod1(k+1,length(Front))]; e=b-a; L2=dot(e,e)
			s=L2>0 ? clamp(dot(p-a,e)/L2,0.0,1.0) : 0.0
			c=a+s*e; d=norm(p-c)
			if d<best*(1-1e-9); best=d; feet=[c]
			elseif d<=best*(1+1e-9); push!(feet,c); best=min(best,d); end
		end
		return sum(feet)/length(feet)
	end
	function AtDepth(p,m)
		q=Foot(p); v=p-q; d=norm(v)
		u=d>1e-12*hf ? v/d : m
		dot(u,m)<0 && (u=m)                     #never back across the front
		return GradedRemeshMLSProject(q+Depth*u,X0,N0,R)
	end
	Raw=Vector{Vector{Float64}}(); Dirs=Vector{Vector{Float64}}()
	for k=1:n
		(a,ma)=Line[k]; (b,mb)=Line[mod1(k+1,n)]; e=b-a; L=norm(e); L>0 || continue
		mid=(a+b)/2
		m=normalize(cross(GradedRemeshSurfaceNormal(mid,X0,N0,R),e))
		dot(m,ma+mb)<0 && (m=-m)
		push!(Raw,AtDepth(mid+sqrt(3)/2*min(L,1.5hf)*m,m)); push!(Dirs,m)
	end
	length(Raw)<3 && return nothing
	for pass=1:3                                #smooth along the line, then back to the depth
		Raw=[AtDepth(0.25Raw[mod1(k-1,length(Raw))]+0.5Raw[k]+0.25Raw[mod1(k+1,length(Raw))],Dirs[k]) for k in eachindex(Raw)]
	end
	all(p->all(isfinite,p),Raw) || return nothing
	Total=sum(norm(Raw[mod1(k+1,length(Raw))]-Raw[k]) for k in eachindex(Raw)); Total>=4hf || return nothing
	#One point per segment of the line before, so the row between the two lines is a strip of staggered,
	#near-equilateral triangles. Only where the spacing has drifted (a tight convex bend crowds the points, a
	#concave one spreads them) is the closest pair merged (gap < 0.6hf) or a point added in the widest gap (> 1.6hf),
	#one at a time, each new point put back at Depth.
	Pts=copy(Raw); Dr=copy(Dirs)
	for pass=1:2length(Raw)
		n2=length(Pts); n2<3 && return nothing
		Gap=[norm(Pts[mod1(k+1,n2)]-Pts[k]) for k=1:n2]
		k=argmin(Gap)
		if Gap[k]<0.6hf
			j=mod1(k+1,n2); m=normalize(Dr[k]+Dr[j])
			Pts[k]=AtDepth((Pts[k]+Pts[j])/2,m); Dr[k]=m; deleteat!(Pts,j); deleteat!(Dr,j)
			continue
		end
		k=argmax(Gap)
		Gap[k]>1.6hf || break
		j=mod1(k+1,n2); m=normalize(Dr[k]+Dr[j])
		insert!(Pts,k+1,AtDepth((Pts[k]+Pts[j])/2,m)); insert!(Dr,k+1,m)
	end
	Out=Tuple{Vector{Float64},Vector{Float64}}[]
	for (q,m) in zip(Pts,Dr)
		c=Foot(q); v=q-c; d=norm(v)
		(d>=0.85Depth && d>0 && dot(v/d,m)>0.5) || continue
		push!(Out,(q,m))
	end
	return Out
end

# Step 3c (Rows > 1): the band between the front and the last line of row points rebuilt as strips between
# consecutive lines. RowLines[loop] = [front points, line 1 points, ..., line Rows points] (positions, in order round
# the loop, as placed in steps 1, 2 and 2b). CGAL's mesh is kept inside the band: the triangles with a point on lines
# 0..Rows-1, or with a point CGAL added nearer the front than the last line (less 0.3 of a row), are removed. What is
# left must have one border loop per front loop, all its points at about the last line's depth (it runs through the
# last line's points, and any point CGAL added in a gap of that line); else (P,T) is returned unchanged. Row k is then
# the strip between line k-1 and line k (GradedRemeshZipper), the last row the strip between line Rows-1 and that
# border; points of lines 1..Rows-1 that step 2/2b could not insert are added here. Triangles are oriented as the
# surface, and the result must be a consistently oriented sheet. Returns P, T and "rebuilt", or why not.
function GradedRemeshStructuredBand(P,T,RowLines,hf,Rows,X0,N0,R)
	all(RL->length(RL)==Rows+1 && all(l->length(l)>=3,RL),RowLines) || return P,T,"a line is missing"
	n=size(P,1); Row=Dict(Int(P[i,1])=>i for i=1:n)
	X=[Vector{Float64}(P[i,2:4]) for i=1:n]; Tv=[[Row[v] for v in t] for t in eachrow(T)]
	tol=(1e-8*hf)^2
	Find(p)=(d=[sum(abs2,x-p) for x in X]; j=argmin(d); d[j]<tol ? j : 0)
	#lines 0..Rows-1: their points in X (added when step 2/2b could not insert them)
	Idx=[[Int[] for k=0:Rows-1] for RL in RowLines]
	InFront=falses(n)
	for (li,RL) in enumerate(RowLines), k=0:Rows-1
		for p in RL[k+1]
			j=Find(p)
			if j==0
				k==0 && return P,T,"a front point is not in the CGAL mesh"
				push!(X,copy(p)); push!(InFront,true); j=length(X)
			end
			InFront[j]=true; push!(Idx[li][k+1],j)
		end
		allunique(Idx[li][k+1]) || return P,T,"line $k has repeated points"
	end
	LastLine=[Set(filter(>(0),[Find(p) for p in RL[Rows+1]])) for RL in RowLines]
	#the last line in order, every point in X (any CGAL did not keep is added; the gaps to CGAL's border filled below)
	LastIdx=Vector{Vector{Int}}()
	for RL in RowLines
		L=Int[]
		for p in RL[Rows+1]
			j=Find(p)
			j==0 && (push!(X,copy(p)); push!(InFront,false); j=length(X))
			push!(L,j)
		end
		allunique(L) || return P,T,"the last line has repeated points"
		push!(LastIdx,L)
	end
	Fronts=[[X[j] for j in I[1]] for I in Idx]
	Hl=[min(hf,sum(norm(F[mod1(k+1,length(F))]-F[k]) for k in eachindex(F))/length(F)) for F in Fronts]
	function FrontDistance(p,F)
		best=Inf
		for k in eachindex(F)
			a=F[k]; b=F[mod1(k+1,length(F))]; e=b-a; L2=dot(e,e)
			s=L2>0 ? clamp(dot(p-a,e)/L2,0.0,1.0) : 0.0
			best=min(best,norm(p-(a+s*e)))
		end
		return best
	end
	Depth(j)=(d=[FrontDistance(X[j],F) for F in Fronts]; li=argmin(d); (d[li],li))
	#a point CGAL added on the front side of the last line (shallower than its shallowest point) is in the band too
	LastDepth=[minimum(FrontDistance(X[j],Fronts[li]) for j in LastIdx[li]) for li in eachindex(LastIdx)]
	for j=1:n
		(InFront[j] || any(j in L for L in LastLine)) && continue
		(d,li)=Depth(j)
		d<LastDepth[li]-0.02*sqrt(3)/2*Hl[li] && (InFront[j]=true)
	end
	Inner=[t for t in Tv if !any(InFront[v] for v in t)]
	isempty(Inner) && return P,T,"nothing is left inside the rows"
	Loops=try GradedRemeshBorderLoops(permutedims(reduce(hcat,Inner))) catch; return P,T,"the mesh inside has a broken border" end
	length(Loops)==length(RowLines) || return P,T,"the mesh inside has $(length(Loops)) border loops, not $(length(RowLines))"
	Inside=Vector{Vector{Int}}(undef,length(RowLines)); taken=falses(length(Loops))
	for li in eachindex(RowLines)
		score=[taken[k] ? -1 : count(in(LastLine[li]),L) for (k,L) in enumerate(Loops)]
		k=argmax(score); score[k]>0 || return P,T,"no border loop inside runs along the last line of loop $li"
		taken[k]=true; Inside[li]=Loops[k]
		for j in Loops[k]
			(d,lj)=Depth(j)
			(lj==li && (Rows-0.3)*sqrt(3)/2*Hl[li]<=d<=(Rows+2)*sqrt(3)/2*Hl[li]) ||
				return P,T,"the mesh inside does not end at the last line's depth"
		end
	end
	#the way round of the kept triangles on the surface (+1: anticlockwise seen from the side the surface normal points
	#to); the strips, built in the order of the lines (the front loop runs the same way as its triangles), must match
	Turn(t)=dot(cross(X[t[2]]-X[t[1]],X[t[3]]-X[t[1]]),GradedRemeshSurfaceNormal((X[t[1]]+X[t[2]]+X[t[3]])/3,X0,N0,R))
	Sense=sign(sum(sign(Turn(t)) for t in Inner))
	Band=Vector{Vector{Int}}()
	for (li,I) in enumerate(Idx), k=1:Rows
		Where=Ref{Any}(nothing)
		Strip=GradedRemeshZipper(I[k],k<Rows ? I[k+1] : LastIdx[li],X;valid=t->Sense*Turn(t)>0,where=Where)
		Strip===nothing && return P,T,"row $k of loop $li cannot be made without a turned triangle (at $(round.(Where[][1];digits=3)))"
		append!(Band,Strip)
	end
	#the last line is held like a front: where CGAL's mesh inside does not end exactly on it (a point CGAL added just
	#inside a gap of the line, a line point CGAL left out), the small gaps between the line and CGAL's border are filled
	for li in eachindex(LastIdx)
		Why=Ref("")
		Fill=GradedRemeshFillGaps(LastIdx[li],Inside[li],X;valid=t->Sense*Turn(t)>0,why=Why)
		Fill===nothing && return P,T,"the gaps between the last line and the mesh inside cannot be filled (loop $li: $(Why[]))"
		append!(Band,Fill)
	end
	New=[Inner;Band]
	#every edge used at most once each way round (a consistently oriented sheet)
	dir=Dict{Tuple{Int,Int},Int}()
	for t in New, k=1:3; e=(t[k],t[mod1(k+1,3)]); dir[e]=get(dir,e,0)+1; end
	all(==(1),values(dir)) || return P,T,"the rebuilt band is not consistently oriented"
	Used=sort(unique(vcat(New...))); Re=Dict(v=>i for (i,v) in enumerate(Used))
	Pn=[collect(1:length(Used)) permutedims(reduce(hcat,X[Used]))]
	Tn=permutedims(reduce(hcat,[[Re[v] for v in t] for t in New]))
	return Pn,Tn,"rebuilt"
end

# Step 3c: the triangles between a closed line L (the last line of row points) and the border loop B of CGAL's mesh
# inside it, both in order the same way round (point numbers into X). B runs through most of L's points (the anchors);
# between two anchors that follow each other on B, the stretch of L and the stretch of B form a small polygon (a point
# CGAL added just inside L, a point of L that CGAL's mesh skipped) that is cut into triangles (ear clipping, every
# triangle valid(t) and holding no other corner of the polygon). Nothing when B has no anchor, the anchors come in
# another order on L, or a polygon cannot be cut.
function GradedRemeshFillGaps(L,B,X;valid=t->true,why=Ref(""))
	n=length(L); At=Dict(v=>k for (k,v) in enumerate(L))
	Anchor=findall(v->haskey(At,v),B)
	isempty(Anchor) && (why[]="no anchor"; return nothing)
	B=circshift(B,-(Anchor[1]-1)); Anchor=findall(v->haskey(At,v),B)
	Out=Vector{Vector{Int}}()
	Inside(p,a,b,c)=begin
		nrm=cross(b-a,c-a); A2=dot(nrm,nrm); A2>0 || return false
		q=p-dot(p-a,nrm)/A2*nrm
		u=dot(cross(c-b,q-b),nrm)/A2; v=dot(cross(a-c,q-c),nrm)/A2
		u>1e-12 && v>1e-12 && 1-u-v>1e-12
	end
	Steps=0
	for (k,ja) in enumerate(Anchor)
		jb=k<length(Anchor) ? Anchor[k+1] : length(B)+1
		a=B[ja]; b=B[mod1(jb,length(B))]
		ka=At[a]; kb=At[b]; step=mod(kb-ka,n); (k==length(Anchor) && length(Anchor)==1) && (step=n)
		step==0 && length(Anchor)>1 && (why[]="anchor repeated"; return nothing)
		Steps+=step
		Lpath=[L[mod1(ka+i,n)] for i=0:step]
		Bpath=B[ja+1:jb-1]
		(length(Lpath)==2 && isempty(Bpath)) && continue
		Poly=[Lpath;reverse(Bpath)]
		while length(Poly)>3
			found=false
			for i in eachindex(Poly)
				t=[Poly[mod1(i-1,length(Poly))],Poly[i],Poly[mod1(i+1,length(Poly))]]
				valid(t) || continue
				any(Inside(X[v],X[t[1]],X[t[2]],X[t[3]]) for v in Poly if !(v in t)) && continue
				push!(Out,t); deleteat!(Poly,i); found=true; break
			end
			found || (why[]="no ear in a polygon of $(length(Poly)) at $(round.(X[Poly[1]];digits=3)) (L path $(length(Lpath)), B path $(length(Bpath)))"; return nothing)
		end
		length(Poly)==3 && (valid(Poly) || (why[]="turned triangle at $(round.(X[Poly[1]];digits=3)) (L path $(length(Lpath)), B path $(length(Bpath)))"; return nothing); push!(Out,copy(Poly)))
	end
	Steps==n || (why[]="anchors go round $(Steps/n) times"; return nothing)
	return Out
end

# The strip of triangles between two closed lines of points A (outer) and B (inner), both in order the same way round
# (point numbers into X): starting at A[1] and the point of B nearest it, each step adds the triangle that closes on
# the shorter of the two possible new edges (A[i+1]-B[j] or A[i]-B[j+1]), until both lines have gone round once.
# For staggered lines (one B point per A segment) this gives the alternating up and down triangles of the row.
# valid(t): whether a triangle faces the right way; where the shorter edge would give a turned triangle (the lines
# converge or diverge, e.g. in a concave bay of the front) the other is taken; nothing when neither is valid.
function GradedRemeshZipper(A,B,X;valid=t->true,where=Ref{Any}(nothing))
	n=length(A); m=length(B)
	j0=argmin([norm(X[b]-X[A[1]]) for b in B]); B=circshift(B,-(j0-1))
	Out=Vector{Vector{Int}}(); i=0; j=0
	while i<n || j<m
		a=A[mod1(i+1,n)]; a2=A[mod1(i+2,n)]; b=B[mod1(j+1,m)]; b2=B[mod1(j+2,m)]
		ta=[a,a2,b]; tb=[a,b2,b]
		oka=i<n && valid(ta); okb=j<m && valid(tb)
		(oka || okb) || (where[]=(X[a],X[a2],X[b],X[b2]); return nothing)
		if oka && (!okb || norm(X[a2]-X[b])<=norm(X[a]-X[b2]))
			push!(Out,ta); i+=1
		else
			push!(Out,tb); j+=1
		end
	end
	return Out
end

# Rows > 1, PinRows: a row point within 0.05hf of a vertex of the input mesh is put on that vertex. In a propagation
# loop the input is the last GradedRemesh mesh, so where the front was held its row lines come back exactly where they
# were (otherwise they could shift by ~1e-2 hf: the row depth follows the mean front edge, which changes as the front
# grows elsewhere); a new front point moves its rows as usual.
function GradedRemeshPin(p,X0,hf)
	d=vec(sum((X0.-p').^2,dims=2)); j=argmin(d)
	return d[j]<(0.05hf)^2 ? Vector{Float64}(X0[j,:]) : p
end

# True when all the points (rows of X) lie in one plane (to rounding): the crack is flat and the MLS projection of
# step 4 would move nothing.
function GradedRemeshIsFlat(X)
	size(X,1)<4 && return true
	c=vec(mean(X,dims=1)); Y=X.-c'
	s=maximum(abs,Y); s>0 || return true
	n=svd(Y).V[:,end]
	return maximum(abs.(Y*n))<=1e-12*s
end

# Points (vectors), triangles (vectors of point rows) and the ring of every point: its number of edges from the
# front (front points 0, the tip row's inner points 1, ...). P: number, x, y, z rows; T: point numbers.
function GradedRemeshRings(P,T)
	n=size(P,1); Row=Dict(Int(P[i,1])=>i for i=1:n)
	X=[P[i,2:4] for i=1:n]; Tv=[[Row[v] for v in T[i,:]] for i=1:size(T,1)]
	nb=[Int[] for i=1:n]; cnt=Dict{Tuple{Int,Int},Int}()
	for t in Tv, j=1:3
		a,b=t[j],t[mod1(j+1,3)]; push!(nb[a],b); push!(nb[b],a); e=minmax(a,b); cnt[e]=get(cnt,e,0)+1
	end
	Ring=fill(typemax(Int),n); Queue=unique([v for (e,c) in cnt if c==1 for v in e]); Ring[Queue].=0
	while !isempty(Queue)
		v=popfirst!(Queue)
		for w in nb[v]; Ring[w]==typemax(Int) && (Ring[w]=Ring[v]+1; push!(Queue,w)); end
	end
	return X,Tv,Ring
end

# Smallest angle (degrees) of the triangle with points a, b, c
GradedRemeshTriMinAngle(a,b,c)=minimum(acosd(clamp(dot(q-p,r-p)/(norm(q-p)*norm(r-p)),-1,1)) for (p,q,r) in ((a,b,c),(b,c,a),(c,a,b)))

# Smallest angle (degrees) of the mesh P (number, x, y, z), T (point numbers)
function GradedRemeshSmallestAngle(P,T)
	Row=Dict(Int(P[i,1])=>i for i=1:size(P,1))
	minimum(GradedRemeshTriMinAngle((P[Row[v],2:4] for v in t)...) for t in eachrow(T))
end

# Smallest angle (degrees) of the triangles just behind the k-th line of points from the front: the triangles whose
# nearest point is k edges from the front (row k+1, the triangles GradedRemeshCleanInnerRow(P,T,k) tidies). Inf when
# there are none.
function GradedRemeshRowSmallestAngle(P,T,k)
	(X,Tv,Ring)=GradedRemeshRings(P,T)
	Smallest=Inf
	for t in Tv
		minimum(Ring[t])==k && (Smallest=min(Smallest,GradedRemeshTriMinAngle(X[t]...)))
	end
	return Smallest
end

# Centroids of the triangles with an angle below MinAngle degrees (where the second pass of step 6 leaves the rows out)
function GradedRemeshSmallAngleSpots(P,T,MinAngle)
	Row=Dict(Int(P[i,1])=>i for i=1:size(P,1))
	Spots=Vector{Vector{Float64}}()
	for t in eachrow(T)
		X=[P[Row[v],2:4] for v in t]
		GradedRemeshTriMinAngle(X...)<MinAngle && push!(Spots,sum(X)/3)
	end
	return Spots
end

# Counts of the defects of a mesh (P: number, x, y, z rows; T: point numbers) that a BEM (TDE) model of the crack
# must not get, by kind ("smallest angle" holds the smallest angle when it is below MinAngle degrees, else 0).
# FrontLoops: the number of front loops the mesh should have (that of the input).
function GradedRemeshDefectCounts(P,T,hf;MinAngle=10.0,FrontLoops=1)
	D=Dict{String,Float64}()
	Row=Dict(Int(P[i,1])=>i for i=1:size(P,1))
	X=[P[i,2:4] for i=1:size(P,1)]; Tv=[[Row[v] for v in T[i,:]] for i=1:size(T,1)]
	cnt=EdgeCount(Tv)
	D["non-manifold edges"]=count(>(2),values(cnt))
	at=Dict{Int,Int}(); for (e,c) in cnt; c==1 && (at[e[1]]=get(at,e[1],0)+1; at[e[2]]=get(at,e[2],0)+1); end
	D["pinched front points"]=count(>(2),values(at))
	D["triangles with three front edges"]=count(t->all(cnt[minmax(t[k],t[mod1(k+1,3)])]==1 for k=1:3),Tv)
	Loops=try length(GradedRemeshBorderLoops(T)) catch; -1 end
	D["front loops not as in the input"]=Loops==FrontLoops ? 0 : 1
	D["crossing triangle pairs"]=length(CrossingPairs(X,Tv))
	D["folded triangles"]=length(FoldedFlapTriangles(X,Tv))
	D["zero-area triangles"]=count(t->norm(cross(X[t[2]]-X[t[1]],X[t[3]]-X[t[1]]))/2<1e-6hf^2,Tv)
	Smallest=minimum(GradedRemeshTriMinAngle(X[t]...) for t in Tv)
	D["smallest angle"]=Smallest<MinAngle ? Smallest : 0.0
	return D
end

# Defects of a mesh (P: number, x, y, z rows; T: point numbers) that a BEM (TDE) model of the crack must not get,
# as a list of text (empty when clean): edges shared by more than two triangles, a front point with more than two
# front edges (pinched), triangles with three front edges, a number of front loops other than FrontLoops, crossing
# triangles (CrossingPairs), folded flaps (FoldedFlapTriangles), triangles of area below 1e-6hf^2, and angles below
# MinAngle degrees. Used by GradedRemesh (step 6) on its result; also useful to check any remeshed crack.
function GradedMeshDefects(P,T,hf;MinAngle=10.0,FrontLoops=1)
	D=GradedRemeshDefectCounts(P,T,hf;MinAngle,FrontLoops)
	Out=String[]
	for k in ("non-manifold edges","pinched front points","triangles with three front edges","front loops not as in the input",
	          "crossing triangle pairs","folded triangles","zero-area triangles")
		D[k]>0 && push!(Out,k=="front loops not as in the input" ? "front loops not as in the input ($FrontLoops)" : "$(Int(D[k])) $k")
	end
	D["smallest angle"]>0 && push!(Out,"smallest angle $(round(D["smallest angle"];digits=1)) degrees")
	return Out
end

# Steps 4b and 5b: whether a tidy-up of the mesh (P,T) (GradedRemeshCleanInnerRow: CleanEdgeTris then
# IsosceliseEdgeTris on the triangles behind a line of row points) is kept. Tidied = (P,T) after it, or nothing when
# it failed. Kept ("kept") when the tidied mesh has no more hard defects of any kind (all those of GradedMeshDefects
# but small angles) than (P,T) had, and the triangles it made are no worse shaped than those it replaced: the smallest
# angle of the new triangles (those not in (P,T), compared by corner positions) is at least that of the removed ones.
# Else the reason it is not kept. (GradedRemeshCleanInnerRow itself only checks that its line comes back unchanged,
# and could return a pinched front or a triangle with three front edges elsewhere.)
function GradedRemeshTidyVerdict(P,T,Tidied,hf;FrontLoops=1)
	Tidied===nothing && return "failed"
	(Pn,Tn)=Tidied
	Before=GradedRemeshDefectCounts(P,T,hf;FrontLoops); After=GradedRemeshDefectCounts(Pn,Tn,hf;FrontLoops)
	Worse=[k for k in keys(After) if k!="smallest angle" && After[k]>Before[k]]
	isempty(Worse) || return "not kept: "*join(Worse,", ")
	Key(Pm,i)=Tuple(round.(Float64.(Pm[i,2:4]);digits=10))
	function Shapes(Pm,Tm)                    #triangle (sorted corner positions) => smallest angle
		Row=Dict(Int(Pm[i,1])=>i for i=1:size(Pm,1)); Out=Dict{Any,Float64}()
		for t in eachrow(Tm)
			r=[Row[v] for v in t]
			Out[Tuple(sort([Key(Pm,i) for i in r]))]=GradedRemeshTriMinAngle((Pm[i,2:4] for i in r)...)
		end
		return Out
	end
	Old=Shapes(P,T); New=Shapes(Pn,Tn)
	Made=[a for (k,a) in New if !haskey(Old,k)]; Gone=[a for (k,a) in Old if !haskey(New,k)]
	isempty(Made) && return "kept"
	minimum(Made)>=minimum(Gone;init=Inf)-1e-9 && return "kept"
	return "not kept: its triangles' smallest angle $(round(minimum(Made);digits=1)) < $(round(minimum(Gone);digits=1)) before"
end
