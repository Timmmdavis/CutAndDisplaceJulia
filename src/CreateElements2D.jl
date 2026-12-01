function CreateElements2D(x,y)
# CreateElements2D: Turns an ordered list of points (a polyline) into 2D line elements (constant
#                   displacement discontinuity, Crouch & Starfield). Port of CreateElements2d.m and
#                   MidPoint_Orientation.m (MATLAB CutAndDisplace), for a single line.
#
# usage:
# (MidPoint,HalfLength,P1,P2,LineNormalVector)=CreateElements2D(x,y)
#
# Arguments: (input)
# x,y               - Vectors of the points along the line, in order. Element i runs from point i
#                     to point i+1, so n points give n-1 elements.
#
# Arguments: (output)
# MidPoint          - [x y] of each element's midpoint.
# HalfLength        - Half length of each element.
# P1,P2             - [x y] of the start and end point of each element.
# LineNormalVector  - [CosAx CosAy] unit normal of each element. For an element running in +x the
#                     normal points to -y (Beta=0), as in the MATLAB code.
#
# Example usage:
# x=collect(range(-1,1,length=21)); y=zeros(21);
# (MidPoint,HalfLength,P1,P2,LineNormalVector)=CreateElements2D(x,y)
#
#  Author: Tim Davis (MATLAB original), Julia port 2026

XBEG=x[1:end-1]; XEND=x[2:end]                                     # start and end x of each element
YBEG=y[1:end-1]; YEND=y[2:end]                                     # start and end y of each element
MidPoint=[(XBEG.+XEND)./2 (YBEG.+YEND)./2]                         # element midpoints
P1=[XBEG YBEG]                                                     # start points
P2=[XEND YEND]                                                     # end points
xd=XEND.-XBEG                                                      # x extent of each element
yd=YEND.-YBEG                                                      # y extent of each element
HalfLength=sqrt.(xd.^2 .+ yd.^2)./2                                # half length of each element
Beta=atan.(yd,xd)                                                  # angle of the element from the x axis (C&S Beta)
LineNormalVector=[sin.(Beta) -cos.(Beta)]                          # unit normal (Beta=0 -> [0 -1])
if any(HalfLength.==0)                                             # repeated points make zero-length elements
	error("Some line segments have 0 length")
end
return MidPoint,HalfLength,P1,P2,LineNormalVector
end
