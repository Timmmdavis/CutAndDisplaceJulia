# Runs the whole test suite with the test report on (test/report/index.html), drawing the unit tests' own figures
# (CairoMakie, through CutAndDisplaceJuliaPlots) and running the tests that need CGAL (BuildCGAL), which
# Pkg.test skips. This is what CI's "Test report" job runs. From the repository folder:
#	julia --project=test/ReportEnv -e 'using Pkg; Pkg.instantiate()'      (once: installs the packages it needs)
#	julia --project=test/ReportEnv test/RunReport.jl
using CutAndDisplaceJulia
import CutAndDisplaceJuliaPlots
const CM = CutAndDisplaceJuliaPlots.CairoMakie       #figures on (see UnitTests/UnitTestHelpers.jl)
import BuildCGAL                                     #the remeshing tests run when this is loaded
push!(ARGS,"--report")
include(joinpath(@__DIR__,"runtests.jl"))
