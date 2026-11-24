isdefined(Main,:TestReport) || include(joinpath(@__DIR__,"TestReport.jl"))
TestReport.describe("Crack with friction increasing along it vs Bürgmann et al.",
	"A 2D-like blade-shaped crack (long in one direction) closed by compression and sheared. Without friction its slip is the elliptical profile of a crack under uniform shear; with a frictional strength that increases linearly from the centre, the slip profile must match Bürgmann's solution. Run twice, with the crack in two orientations and scales (1e-4 and 1e4), to check the contact/friction solver for scale and orientation.",
	reference="Pollard & Segall (1987) for the frictionless slip; Bürgmann et al. (1994) for linearly increasing friction",
	setup=["Crack: blade fault mesh (500 triangles), half-length a = 1e-4 (case 1) and 1e4 (case 2)",
	       "Remote stresses: shear 1·a along the crack, compression −0.05·a across it (keeps the walls closed)",
	       "Friction: μ = 0, cohesion Sf = |x| (strength grows linearly away from the centre)",
	       "Full space: G = 1, ν = 0.25",
	       "Checked at points within 0.9 a of the centre"])
#Test case comparing to 2D crack with linearly increasing cohesive profile.

#Start creating vars for function: 
println("creating func vars")

#Load triangles and points from file (mesh)
SurfaceDir=CutAndDisplaceJulia.LoadData(CutAndDisplaceJulia,"BladeFaultShort_500Tris_Vertical_NorthDip_0.5.ts")
(Points,Triangles)=CutAndDisplaceJulia.GoCadAsciiReader(SurfaceDir)

println("Flattening surface in Y")
Points[:,3]=Points[:,3]*0; 
println("Scaling on")
SclCrck=0.0001;
Points[:,2:4]=Points[:,2:4].*SclCrck;

#Compute triangle properties
(FaceNormalVector,MidPoint)=CutAndDisplaceJulia.CreateFaceNormalAndMidPoint(Points,Triangles)
n=length(Triangles[:,1]);
n2=length(Points[:,1]);

(P1,P2,P3)=CutAndDisplaceJulia.CreateP1P2P3( Triangles,Points )

#Elastic constants
G=ShearModulus(1.); 
ν=PoissonsRatio(0.25);
(K,E,λ,ν,G) = CutAndDisplaceJulia.ElasticConstantsCheck(G,ν);

# Which bits we want to compute
HSFlag=0; #const 
		
#Traction vector
σxx = zeros(n);	
σyy = fill(-0.05*SclCrck,n);#force faces closed	
σzz = zeros(n);	
σxy = fill(SclCrck,n);	
σxz = zeros(n);
σyz = zeros(n);

###########WithFriction###################
Stress=Stresses(σxx,σyy,σzz,σxy,σxz,σyz);
FixedEls=zeros(n,1);
#Set BoundaryConditions
Traction=Tractions(zeros(n),zeros(n),zeros(n))
#Friction parameters
µ=0.0;
Sf  = abs.(MidPoint[:,1]); 
Friction=FrictionParameters(µ,Sf);
BoundaryConditions=MixedBoundaryConditionsFriction(MixedBoundaryConditions(Stress,Traction),Friction);
#Calculate slip on faces
(DnF, DssF, DdsF)=CutAndDisplaceJulia.SlipCalculator3D(P1,P2,P3,ν,G,λ,MidPoint,FaceNormalVector,HSFlag,BoundaryConditions,FixedEls);

###########WithoutFriction###################
BoundaryConditions=Stresses(σxx,σyy,σzz,σxy,σxz,σyz);
#Calculate slip on faces
(Dn, Dss, Dds)=CutAndDisplaceJulia.SlipCalculator3D(P1,P2,P3,ν,G,λ,MidPoint,FaceNormalVector,HSFlag,BoundaryConditions,FixedEls);


#Driving Traction
Ts=abs.(σxy[1]);
a = SclCrck;  #Unit half length 
x=MidPoint[:,1]; #Along x axis
Good=abs.(MidPoint[:,3]).<(SclCrck); #Remove points that are not close to crack centre
x=x[Good]
Dss=abs.(Dss[Good])
DssF=abs.(DssF[Good])
#Analytical solution (no Friction)
(Slip_UniformRemote,~)=CutAndDisplaceJulia.PollardSegall1987_FractureSlipProfile(G,ν,0.0,Ts,x,a);
#Analytical solution (Friction)
Slip_IncreasingFriction=CutAndDisplaceJulia.Burgmann1994_FractureLinearFrictionSlipProfile(G,ν,Ts,x,a);

#Compute the percent error between analytical and numerical
ResidualPercentDs=CutAndDisplaceJulia.BAsPercentOfA(Slip_UniformRemote,Dss);
ResidualPercentDsF=CutAndDisplaceJulia.BAsPercentOfA(Slip_IncreasingFriction,DssF);

ResidualSumDs=sum(ResidualPercentDs.-100)
ResidualSumDsF=sum(ResidualPercentDsF.-100)
@info ResidualSumDs ResidualSumDsF

#Only check values that are not within 10% of the tipline
Good=(abs.(x)).<0.9*SclCrck;
ResidualPercentDs=ResidualPercentDs[Good];
ResidualPercentDsF=ResidualPercentDsF[Good];
@info ResidualPercentDs ResidualPercentDsF

#Test this has not changed 
TestReport.mesh(P1,P2,P3;label="Case 1: crack in the x-z plane",view=:face)
TestReport.compare("Case 1: slip, no friction",Dss,Slip_UniformRemote;x=x./a,xlabel="x / a",ylabel="slip",tol="within 36% for |x| < 0.9a")
TestReport.compare("Case 1: slip, friction increasing from the centre",DssF,Slip_IncreasingFriction;x=x./a,xlabel="x / a",ylabel="slip",tol="within 36% for |x| < 0.9a")
lim=36; #Percent error limit
if any((abs.(ResidualPercentDs.-100)).>lim) || any((abs.(ResidualPercentDsF.-100)).>lim) 
 	error("Residual displacement too high, some over $lim%")
end
lim=1400; #Sum of percent error
if ResidualSumDs>lim || ResidualSumDsF>lim
 	error("Sum of Residual displacement percentages too high, over $lim%")
end


#=
#To Draw
using Plots
gr()
y=[Slip_UniformRemote Dss];
plot1=scatter(x,y,title="R vs Shear Disp, An=y1 BEM=y2")
y=[Slip_IncreasingFriction DssF];
plot2=scatter(x,y,title="R vs Normal Disp, An=y1 BEM=y2")
plot(plot1,plot2,layout=(2,1))
=#


###################################################################################################
#Run flat surface

PointsTmp=Points[:,4];
Points[:,4]=Points[:,3];
Points[:,3]=PointsTmp;
println("Scaling on")
SclCrck2=1e4;
Points[:,2:4]=Points[:,2:4]./SclCrck; #reset to 1 as half length
SclCrck=SclCrck2;
Points[:,2:4]=Points[:,2:4].*SclCrck; #use a difference scaling

#Compute triangle properties
(FaceNormalVector,MidPoint)=CutAndDisplaceJulia.CreateFaceNormalAndMidPoint(Points,Triangles)
n=length(Triangles[:,1]);
n2=length(Points[:,1]);

(P1,P2,P3)=CutAndDisplaceJulia.CreateP1P2P3( Triangles,Points )

#Elastic constants
G=ShearModulus(1.); 
ν=PoissonsRatio(0.25);
(K,E,λ,ν,G) = CutAndDisplaceJulia.ElasticConstantsCheck(G,ν);

# Which bits we want to compute
HSFlag=0; #const 

#Traction vector
σxx = zeros(n);	
σyy = zeros(n);#force faces closed	
σzz = fill(-0.05*SclCrck,n);	
σxy = zeros(n);	
σxz = fill(1*SclCrck,n);
σyz = zeros(n);

###########WithFriction###################
Stress=Stresses(σxx,σyy,σzz,σxy,σxz,σyz);
FixedEls=zeros(n,1);
#Set BoundaryConditions
Traction=Tractions(zeros(n),zeros(n),zeros(n))
#Friction parameters
µ=0.0;
Sf  = abs.(MidPoint[:,1]); 
Friction=FrictionParameters(µ,Sf);
BoundaryConditions=MixedBoundaryConditionsFriction(MixedBoundaryConditions(Stress,Traction),Friction);
#Calculate slip on faces
(DnF, DssF, DdsF)=CutAndDisplaceJulia.SlipCalculator3D(P1,P2,P3,ν,G,λ,MidPoint,FaceNormalVector,HSFlag,BoundaryConditions,FixedEls);

###########WithoutFriction###################
BoundaryConditions=Stresses(σxx,σyy,σzz,σxy,σxz,σyz);
#Calculate slip on faces
(Dn, Dss, Dds)=CutAndDisplaceJulia.SlipCalculator3D(P1,P2,P3,ν,G,λ,MidPoint,FaceNormalVector,HSFlag,BoundaryConditions,FixedEls);


#Driving Traction
Ts=abs.(σxz[1]);
a = SclCrck;  #Unit half length 
x=MidPoint[:,1]; #Along x axis
Good=abs.(MidPoint[:,2]).<(SclCrck); #Remove points that are not close to crack centre
x=x[Good]
Dds=abs.(Dds[Good])
DdsF=abs.(DdsF[Good])
#Analytical solution (no Friction)
(Slip_UniformRemote,~)=CutAndDisplaceJulia.PollardSegall1987_FractureSlipProfile(G,ν,0.0,Ts,x,a);
#Analytical solution (Friction)
Slip_IncreasingFriction=CutAndDisplaceJulia.Burgmann1994_FractureLinearFrictionSlipProfile(G,ν,Ts,x,a);

#Compute the percent error between analytical and numerical
ResidualPercentDs=CutAndDisplaceJulia.BAsPercentOfA(Slip_UniformRemote,Dds);
ResidualPercentDsF=CutAndDisplaceJulia.BAsPercentOfA(Slip_IncreasingFriction,DdsF);

ResidualSumDs=sum(ResidualPercentDs.-100)
ResidualSumDsF=sum(ResidualPercentDsF.-100)
@info ResidualSumDs ResidualSumDsF

#Only check values that are not within 10% of the tipline
Good=(abs.(x)).<0.9*SclCrck;
ResidualPercentDs=ResidualPercentDs[Good];
ResidualPercentDsF=ResidualPercentDsF[Good];
@info ResidualPercentDs ResidualPercentDsF

#Test this has not changed 
TestReport.compare("Case 2: slip, no friction",Dds,Slip_UniformRemote;x=x./a,xlabel="x / a",ylabel="slip",tol="within 36% for |x| < 0.9a")
TestReport.compare("Case 2: slip, friction increasing from the centre",DdsF,Slip_IncreasingFriction;x=x./a,xlabel="x / a",ylabel="slip",tol="within 36% for |x| < 0.9a")
lim=36; #Percent error limit
if any((abs.(ResidualPercentDs.-100)).>lim) || any((abs.(ResidualPercentDsF.-100)).>lim) 
 	error("Residual displacement too high, some over $lim%")
end
lim=1400; #Sum of percent error
if ResidualSumDs>lim || ResidualSumDsF>lim
 	error("Sum of Residual displacement percentages too high, over $lim%")
end

println("Test Passed")

#=
#To Draw
using Plots
gr()
y=[Slip_UniformRemote Dds];
plot1=scatter(x,y,title="R vs Shear Disp, An=y1 BEM=y2")
y=[Slip_IncreasingFriction DdsF];
plot2=scatter(x,y,title="R vs Normal Disp, An=y1 BEM=y2")
plot(plot1,plot2,layout=(2,1))
=#

using UnicodePlots
plt=scatterplot(vec(x),vec(Slip_UniformRemote), title = "Slip of line crack walls \n r=$a [m] ts=$Ts [MPa] G=$G [MPa] ν=$ν",
 name = "analytical", xlabel = "x [m]", ylabel = "ds [m]", canvas = DotCanvas)
scatterplot!(plt, vec(x),vec(Dds), color = :blue, name = "numerical $n tris")
println(plt) #need when running as test case

plt=scatterplot(vec(x),vec(Slip_IncreasingFriction), title = "Slip of line crack walls - linear cohesion profile \n r=$a [m] ts=$Ts [MPa] G=$G [MPa] ν=$ν",
 name = "analytical", xlabel = "x [m]", ylabel = "ds [m]", canvas = DotCanvas)
scatterplot!(plt, vec(x),vec(DdsF), color = :blue, name = "numerical $n tris")
println(plt) #need when running as test case
