function RemoveDodgyNewEdges(P1,P2,P3,Points,Triangles,FaceNormalVector,MidPoint,OnlyEdgePoints,max_target_edge_length)
#After AdvancingFrontReconstruction we often end with a manifold mesh with
#large edge tris over the top and small slither tris connecting the new edge
#points. This function first removes the large triangles by assuming we only
#propagate a max of the original tri  edge length. Then it removes these small
#slithers by assuming tris that are only connected to the new edge points and
#not the original meshshould be removed. Finally it removes tris that leave the
#front pinched (touching itself at a vertex)


( Area,HalfPerimeter ) = AreaOfTriangle3D( P1[:,1],P1[:,2],P1[:,3],P2[:,1],P2[:,2],P2[:,3],P3[:,1],P3[:,2],P3[:,3] );
#(IntAngA,IntAngB,IntAngC)=CutAndDisplaceJulia.CalculateInternalTriAngles(P1,P2,P3)

#Clean up Advancing front result - remove overly long edges
GoodTris=HalfPerimeter.*(2/3) .< max_target_edge_length*1.5
P1=copy(P1[GoodTris,:])
P2=copy(P2[GoodTris,:])
P3=copy(P3[GoodTris,:])
NoRemoved=sum(GoodTris.==false)
if NoRemoved>0
    println("Removed $NoRemoved faces from AdvancingFront as their area was too large")
    (Triangles,Points)=CreateTrianglesPointsFromP1P2P3(P1,P2,P3)
    (FaceNormalVector,MidPoint)=CutAndDisplaceJulia.CreateFaceNormalAndMidPoint(Points,Triangles)
end

(SortedTriangles,ConnectedEdge)=ConnectedConstraints(P1,P2,P3,MidPoint)

#number of connected tris (Sorted tris rows not == to 0)
NoConnections=sum(SortedTriangles.!=0,dims=2)
EdgeTri=NoConnections.<3 #- edge tri

good=fill(true,size(P1,1))

#Only use unique ones
OnlyEdgePoints=unique(OnlyEdgePoints,dims=1)
#All my exports to .off and .xyz etc are in 13 trailing point digits
OnlyEdgePoints=round.(OnlyEdgePoints,digits=13)
P1=round.(P1,digits=13)
P2=round.(P2,digits=13)
P3=round.(P3,digits=13)

#We loop to remove edge vectors that are bad based on the tri normal below too
rerunFunc=1
while rerunFunc==1
    rerunFunc=0 #switched back on if needed

    #loop to remove tris that consist entirely of only edge points, we only want
    #tris that are connected to the previous mesh
    for i = 1:size(P1,1)

        NoEdgePoints=0 #reset
        
        for j=1:size(OnlyEdgePoints,1)

            testP1=P1[i,:]==OnlyEdgePoints[j,:]
            testP2=P2[i,:]==OnlyEdgePoints[j,:]
            testP3=P3[i,:]==OnlyEdgePoints[j,:]

            if testP1
                NoEdgePoints+=1
            end 
            if testP2
                NoEdgePoints+=1
            end
            if testP3
                NoEdgePoints+=1
            end
        end
        #If it only contains our new points (not the previous mesh points) its set
        #to invalid and we remove it
        if NoEdgePoints==3
            good[i]=false
            continue
        end

        #Part 2 - remove edges with over 90 degrees between connected face normal
        #vectors We only do when more bad connectons than good. The propagation
        #algorithm doesnt allow for over 90 degree turns. This is because in rare
        #cases the algorithm to remove bad tris above doesnt quite catch all the
        #baddies. Sometimes new tris go from outer edge new points to old outer
        #tris in a dodgy way
        if NoEdgePoints>0
            #if EdgeTri[i] #if its an edge triangle
                
                GoodCons=0; #reset
                BadCons=0;

                for j=1:3
                    if SortedTriangles[i,j]==0
                        continue
                    end
                    if good[SortedTriangles[i,j]]==false
                        continue
                    end
                    ConnectedNormal=FaceNormalVector[SortedTriangles[i,j],:]
                    CurrentNormal=FaceNormalVector[i,:]
                    CosCurve=dot(vec(ConnectedNormal),vec(CurrentNormal))
                    #Catches errors when vectors are not quite perfect (dot just past ±1)
                    AngBetweenNormals=acos(clamp(CosCurve,-1.0,1.0))


                    if AngBetweenNormals>(pi/2) #bigger than 90
                        BadCons+=1;
                    else    #smaller
                        GoodCons+=1
                    end

                end    
                #Only remove if its mainly got bad connections
                if BadCons>=GoodCons 
                    #Only do if not already set
                    if good[i]==true
                        good[i]=false
                        rerunFunc=1 #rerun!
                    end
                end

        end

    end
end


P1=copy(P1[good,:])
P2=copy(P2[good,:])
P3=copy(P3[good,:]) 
NoRemoved=sum(good.==false)

if NoRemoved>0
    println("Removed $NoRemoved faces from AdvancingFront as they were only the new tip points")
end
#Last, after all the removals above (any of which can leave or expose one): un-pinch the front. The front is
#pinched where a front vertex has more than two free edges, i.e. the front touches itself there, usually with a
#spike triangle hanging off it. The edge sorting in CleanEdgeTris / GradedRemesh cannot follow such a front (error
#"Whats happening here"), and CGAL connected components does not see it as the faces are still joined along edges.
#At each pinched vertex we remove the triangle with the most free edges (the smaller if tied) and repeat.
(Triangles,Points)=CreateTrianglesPointsFromP1P2P3(P1,P2,P3)
#Flaps and fins folded back over the mesh (AdvancingFront can fold a strip of triangles under the front, or wrap a cluster of points below it, anywhere along
#it, not only at the new points): cut the mesh at every >90° fold and drop the pieces off the main sheet
NoFlaps=0
for flapround=1:5
    Flaps=FoldedFlapTriangles([Points[i,2:4] for i=1:size(Points,1)],[Triangles[i,:] for i=1:size(Triangles,1)])
    isempty(Flaps) && break
    NoFlaps+=length(Flaps)
    good=[!(i in Flaps) for i=1:size(P1,1)]
    P1=P1[good,:]; P2=P2[good,:]; P3=P3[good,:]
    (Triangles,Points)=CreateTrianglesPointsFromP1P2P3(P1,P2,P3)
end
if NoFlaps>0
    println("Removed $NoFlaps faces from AdvancingFront that were folded back over the mesh")
end
NoPinched=0
for pinchround=1:20
    nT=size(Triangles,1)
    EdgeCount=Dict{Tuple{Int,Int},Int}()
    for k=1:nT, (a,b) in ((1,2),(2,3),(3,1))
        e=minmax(Triangles[k,a],Triangles[k,b])
        EdgeCount[e]=get(EdgeCount,e,0)+1
    end
    FreeEdges(k)=[EdgeCount[minmax(Triangles[k,a],Triangles[k,b])]==1 for (a,b) in ((1,2),(2,3),(3,1))]
    FreeEdgesAtVertex=Dict{Int,Int}()
    for (e,c) in EdgeCount
        if c==1
            FreeEdgesAtVertex[e[1]]=get(FreeEdgesAtVertex,e[1],0)+1
            FreeEdgesAtVertex[e[2]]=get(FreeEdgesAtVertex,e[2],0)+1
        end
    end
    ( TriArea,~ ) = AreaOfTriangle3D( P1[:,1],P1[:,2],P1[:,3],P2[:,1],P2[:,2],P2[:,3],P3[:,1],P3[:,2],P3[:,3] );
    pinchbad=fill(false,nT)
    for (v,c) in FreeEdgesAtVertex
        if c>2
            cand=[k for k=1:nT if any(Triangles[k,:].==v) && any(FreeEdges(k))]
            if !isempty(cand)
                nfree=[sum(FreeEdges(k)) for k in cand]
                best=findall(nfree.==maximum(nfree))
                pinchbad[cand[best[argmin(vec(TriArea[cand[best]]))]]]=true
            end
        end
    end
    if !any(pinchbad)
        break
    end
    NoPinched+=sum(pinchbad)
    P1=copy(P1[.!pinchbad,:])
    P2=copy(P2[.!pinchbad,:])
    P3=copy(P3[.!pinchbad,:])
    (Triangles,Points)=CreateTrianglesPointsFromP1P2P3(P1,P2,P3)
end
if NoPinched>0
    println("Removed $NoPinched faces from AdvancingFront to un-pinch the front")
end

return P1,P2,P3,Points,Triangles
end
