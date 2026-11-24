isdefined(Main,:TestReport) || include(joinpath(@__DIR__,"TestReport.jl"))
TestReport.describe("Stresses under a valley vs Savage: gravity and topography",
	"A long valley cut into a free surface under gravity (plane strain). The topographic surface is meshed with triangles and made traction-free; the stresses below the valley, added to the gravitational stress, are compared with Savage's analytical solution.",
	reference="Savage (1984), gravity-induced stresses in long ridges and valleys; gravitational stress as in Martel & Muller (2000)",
	setup=["Surface: valley profile (a = 2, b = −1), 1000 triangles, long along y; the parts beyond the profile are fixed and removed",
	       "Loading: gravity, density 1, g = 1, σzz = ρgz, σxx = ν/(1−ν)·ρgz, σyy plane strain, no tectonic stress",
	       "Full space with the surface made traction-free: G = 1, ν = 0.25",
	       "Observation points: 50 × 46 grid below the valley in the x-z plane"])
#Test case comparing to Penny shaped crack

#Start creating vars for function: 
println("creating func vars")

#Load triangles and points from file (mesh)
SurfaceDir=CutAndDisplaceJulia.LoadData(CutAndDisplaceJulia,"ValleySurface_ProperEq_1000Faces.ts")
(Points,Triangles)=CutAndDisplaceJulia.GoCadAsciiReader(SurfaceDir)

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

#Locked Els
FixedEls= zeros(size(Triangles[:,1])); 

#TEST locking edges MATLAB CODE FOR MOMENT
#TR = triangulation(Triangles,Points(:,2:4));
#[TotalConnectionDistance,SortedTriangles,Noconnections] = ConnectedTrianglesFinder(TR,MidPoint);
#Flag= Noconnections(:,2)<3;
#Fdisp(Flag)=1;


#Set BoundaryConditions
P=1; 		#Density of elastic material 
g=1;		#Acceleration due to gravity
Tectsx=0; 	#Tectonic stress (xx)
σxx = ((ν/(1-ν))*P*g*.+MidPoint[:,3]).+Tectsx;	#Equation 1b, Martel and Muller
σzz = P*g*.+MidPoint[:,3];			#Equation 1a, Martel and Muller
σyy = ν*(σxx.+σzz);					#Plane strain conditions
σxy = zeros(size(σxx));          					#Positive is right lateral movement
σxz = zeros(size(σxx));
σyz = zeros(size(σxx));
BoundaryConditions=Stresses(σxx,σyy,σzz,σxy,σxz,σyz);

#Calculate slip on faces
(Dn, Dss, Dds)=CutAndDisplaceJulia.SlipCalculator3D(P1,P2,P3,ν,G,λ,MidPoint,FaceNormalVector,HSFlag,BoundaryConditions,FixedEls);

(FixedEls,Triangles,FaceNormalVector,MidPoint,P1,P2,P3)=
CutAndDisplaceJulia.RemoveFixedElements3D(FixedEls,Triangles,FaceNormalVector,MidPoint,P1,P2,P3)

#A and B describing slope, See paper for diagram
a=2;
b=-1;
#Setting up grid points U and V, these are mapped to a different location
#later
# Start some vectors (spaced points)
xx = range(0,stop=4,length=50); #linspace deprecated
yy = range(-0.3265,stop=-4,length=46); #linspace deprecated
(u,v)=CutAndDisplaceJulia.meshgrid(xx,yy);
#Analytical solution
(σxxAn,σyyAn,σxyAn,xobs,yobs) = CutAndDisplaceJulia.Savage1984_GravityValleyStress(Tectsx,P*g,ν,a,b,u,v);


X=xobs[:].+50;
Y=zeros(size(X));
Z=yobs[:];
DispFlag=1;
StrainFlag=1;

Ux=zeros(size(X));
StrainInfVector=Strains([],[],[],[],[],[]);
DispInfVector=Disps([],[],[]);
(StrainAtInfPoints,DispAtInfPoints)= 
CutAndDisplaceJulia.TD(X,Y,Z,P1,P2,P3,Dss,Dds,Dn,ν,G,DispFlag,StrainFlag,HSFlag,StrainInfVector,DispInfVector)

#Converting strains to stress tensor influences  
(Stress) = CutAndDisplaceJulia.HookesLaw3DStrain2Stress(StrainAtInfPoints,λ,G);


#Adding vertical Stress profile: 
σxxGrav = (ν/(1-ν))*P*g.*Z;	#Equation 1b, Martel and Muller
σzzGrav = P*g.*Z;				#Equation 1a, Martel and Muller
σxzGrav =zeros(size(σxxGrav));
σxx=σxxGrav.+Stress.σxx;
σzz=σzzGrav.+Stress.σzz;
σxz=σxzGrav.+Stress.σxz;


#Printing results (residual) - NOTE THE DIFFERENCT COORDINATE SYSTEMS 2D vs 3D
σxxRes=σxx.-σxxAn[:];
σxxRes=σxxRes[isnan.(σxxRes).==0];#removing nans to get proper mean
σzzRes=σzz.-σyyAn[:];
σzzRes=σzzRes[isnan.(σzzRes).==0];#removing nans to get proper mean
σxzRes=σxz.-σxyAn[:];
σxzRes=σxzRes[isnan.(σxzRes).==0];#removing nans to get proper mean

using Statistics
TestReport.mesh(P1,P2,P3;label="Valley surface")
TestReport.compare("σxx below the valley",σxx,σxxAn[:];xlabel="σxx, Savage",ylabel="σxx, BEM",tol="mean error < 0.15")
TestReport.compare("σzz below the valley",σzz,σyyAn[:];xlabel="σzz, Savage",ylabel="σzz, BEM",tol="mean error < 0.15")
TestReport.compare("σxz below the valley",σxz,σxyAn[:];xlabel="σxz, Savage",ylabel="σxz, BEM",tol="mean error < 0.15")
P=[Statistics.mean(σxxRes[:]) Statistics.mean(σzzRes[:]) Statistics.mean(σxzRes[:])];
@info P
if any(P.>0.15)
 error("Error in surrounding grid is too large. This no longer matches analytical solutions, check the comparative images")
else
 println("Everything looks good, checks the mean σxx σzz σxz residual of all points is below 0.15")
end



#=
#Draw
struct PlotAn;	σxx;σyy;σxy; end
struct PlotNum;	σxx;σyy;σxy; end
AnalyticalResults=PlotAn(σxxAn,σyyAn,σxyAn)
NumericalResults=PlotNum(σxx,σzz,σxz)
#Get fields in structure
FieldsInStructAn=fieldnames(typeof(AnalyticalResults));
FieldsInStructNum=fieldnames(typeof(NumericalResults));
for i=1:length(FieldsInStructAn)
	AnStr=FieldsInStructAn[i];
	NumStr=FieldsInStructNum[i];
	println(AnStr)
	AnVal=getfield(AnalyticalResults, FieldsInStructAn[i])
	NumVal=getfield(NumericalResults, FieldsInStructNum[i])
	min = minimum(AnVal[:]);
	max = maximum(AnVal[:]);
	NumValue=reshape(NumVal,size(xobs))
	AnValue=reshape(AnVal,size(xobs))
	x=xobs;
	y=yobs;
	using NaNMath
	steps=10; #Steps from centre to top. 
	Spacing=(max-min)./10;
	levels = [min:Spacing:max;]
	using PyPlot
	figure()
	plt.subplot(211)
	contourf(x,y,NumValue, levels=levels);
	cbar = colorbar();
	plt.title("Numerical Result $AnStr");
	plt.subplot(212)
	contourf(x,y,AnValue, levels=levels);
	cbar = colorbar();
	plt.title("Analytical Result $NumStr")
end
 =#