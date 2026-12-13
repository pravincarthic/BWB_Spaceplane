import sys
from OCP.STEPControl import STEPControl_Reader
from OCP.BRepBuilderAPI import BRepBuilderAPI_NurbsConvert
from OCP.BRepTools import BRepTools
from OCP.TopoDS import TopoDS
r = STEPControl_Reader()
r.ReadFile(sys.argv[1]); r.TransferRoots()
shape = r.OneShape()
c = BRepBuilderAPI_NurbsConvert(shape, True)
BRepTools.Write_s(c.Shape(), sys.argv[2])
print("written", sys.argv[2])