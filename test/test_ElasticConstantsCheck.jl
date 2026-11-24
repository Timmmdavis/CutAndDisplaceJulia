isdefined(Main,:TestReport) || include(joinpath(@__DIR__,"TestReport.jl"))
TestReport.describe("Elastic constants: conversions between every pair",
	"Starting from a shear modulus and Poisson's ratio, ElasticConstantsCheck converts through every pair of input constants (K-E, K-λ, K-ν, K-G, E-λ, E-ν, E-G, λ-ν, λ-G) and must come back to the values it started with.",
	setup=["Start: G = 50, ν = 0.01 (an extreme ν on purpose)"])
#Test case checking that the elastic constants functions returns the right values

GIn=ShearModulus(50); 
νIn=PoissonsRatio(0.01);

@info GIn.G
@info νIn.ν

(K,E,λ,ν,G) = CutAndDisplaceJulia.ElasticConstantsCheck(GIn,νIn);
K=BulkModulus(K);E=YoungsModulus(E);

(K,E,λ,ν,G) = CutAndDisplaceJulia.ElasticConstantsCheck(K,E);
K=BulkModulus(K);λ=LamesConstant(λ)

(K,E,λ,ν,G) = CutAndDisplaceJulia.ElasticConstantsCheck(K,λ);
K=BulkModulus(K);ν=PoissonsRatio(ν)

(K,E,λ,ν,G) = CutAndDisplaceJulia.ElasticConstantsCheck(K,ν);
K=BulkModulus(K);G=ShearModulus(G)

(K,E,λ,ν,G) = CutAndDisplaceJulia.ElasticConstantsCheck(K,G);
E=YoungsModulus(E);λ=LamesConstant(λ)

(K,E,λ,ν,G) = CutAndDisplaceJulia.ElasticConstantsCheck(E,λ);
E=YoungsModulus(E);ν=PoissonsRatio(ν)

(K,E,λ,ν,G) = CutAndDisplaceJulia.ElasticConstantsCheck(E,ν);
E=YoungsModulus(E);G=ShearModulus(G)

(K,E,λ,ν,G) = CutAndDisplaceJulia.ElasticConstantsCheck(E,G);
λ=LamesConstant(λ);ν=PoissonsRatio(ν)

(K,E,λ,ν,G) = CutAndDisplaceJulia.ElasticConstantsCheck(λ,ν);
λ=LamesConstant(λ);G=ShearModulus(G)

(K,E,λ,ν2,G2) = CutAndDisplaceJulia.ElasticConstantsCheck(λ,G);

@info GIn.G 	G2
@info νIn.ν	ν2

TestReport.value("G after the round trip",G2,GIn.G;tol="isapprox")
TestReport.value("ν after the round trip",ν2,νIn.ν;tol="isapprox")
if !isapprox(GIn.G,G2) || !isapprox(νIn.ν,ν2)
	error("Error! Values not equal after passing through the elastic constants check")
end

println("Test Passed")

