"""
This script generates Overhangs by stringing together Arcs, allowing successful fdm-3d-printing of large 90 deg overhangs!
The genius Idea is emerged from Steven McCulloch, who coded a demonstration and the basic mechanics: https://github.com/stmcculloch/arc-overhang
This python script builds up on that and offers a convinient way to integrate the ArcOverhangs into an existing gcode-file.

HOW TO USE: 
Option A) open your system console and type 'python ' followed by the path to this script and the path of the gcode file. Will overwrite the file.
Option B) open PrusaSlicer, go to print-settings-tab->output-options. Locate the window for post-processing-script. 
    In that window enter: full path to your python exe,emtyspace, full path to this script.
    If the python path contains any empty spaces, mask them as described here: https://manual.slic3r.org/advanced/post-processing
=>PrusaSlicer will execute the script after the export of the Gcode, therefore the view in the window wont change. Open the finished gcode file to see the results.

If you want to change generation settings: Scroll to 'Parameter' section. Settings from PrusaSlicer will be extracted automaticly from the gcode.

Requirements:
Python 3.5+ and the librarys: shapely 1.8+, numpy 1.2+, numpy-hilbert-curve matplotlib for debugging
Slicing in PrusaSlicer is mandatory.
Tested only in PrusaSlicer 2.5&Python 3.10, other versions might need adapted keywords.

Notes:
This code is a little messy. Usually I would devide it into multiple files, but that would compromise the ease of use.
Therefore I divided the code into sections, marked with ###
Feel free to give it some refactoring and add more functionalities!
Used Coding-Flavour: variable Names: smallStartEveryWordCapitalized, 'to' replaced by '2', same for "for"->"4". Parameters: BigStartEveryWordCapitalized

Known issues:
-pointsPerCircle>80 might give weird results
-MaxDistanceFromPerimeter >=2*perimeterwidth might weird result.
-avoid using the code multiple times onto the same gcode, since the bridge infill is deleted when the arcs are generated.
"""
#!/usr/bin/python
import sys
import os
from shapely import Point, Polygon, LineString, GeometryCollection, MultiLineString, MultiPolygon
from shapely.ops import nearest_points
from shapely.ops import linemerge, unary_union
import matplotlib.pyplot as plt
import numpy as np
from ast import literal_eval
import warnings
import random
import platform
#from hilbertcurve.hilbertcurve import HilbertCurve
from hilbert import decode, encode
import re
import sys
import logging
import os
import argparse
import math
########## Parameters  - adjust values here as needed ##########
def makeFullSettingDict(gCodeSettingDict:dict) -> dict: 
    """Merge Two Dictionarys and set some keys/values explicitly"""
    #the slicer-settings will be imported from GCode. But some are Arc-specific and need to be adapted by you.
    AddManualSettingsDict={
        #adapt these settings as needed for your specific geometry/printer:
        "CheckForAllowedSpace":False,# use the following x&y filter or not
        "AllowedSpaceForArcs": Polygon([[0,0],[500,0],[500,500],[0,500]]),#have control in which areas Arcs shall be generated
        "ArcCenterOffset":2, # Unit:mm, prevents very small Arcs by hiding the center in not printed section. Make 0 to get into tricky spots with smaller arcs.
        "ArcMinPrintSpeed":0.5*60,#Unit:mm/min
        "ArcPrintSpeed":1.5*60, #Unit:mm/min
        #"ArcPrintTemp":gCodeSettingDict.get("temperature"), # unit: Celsius
        "ArcTravelFeedRate":30*60, # slower travel speed, Unit:mm/min
        "ExtendIntoPerimeter":1.5*gCodeSettingDict.get("perimeter_extrusion_width"), #min=0.5extrusionwidth!, extends the Area for arc generation, put higher to go through small passages. Unit:mm
        "MaxDistanceFromPerimeter":2*gCodeSettingDict.get("perimeter_extrusion_width"),#Control how much bumpiness you allow between arcs and perimeter. lower will follow perimeter better, but create a lot of very small arcs. Should be more that 1 Arcwidth! Unit:mm
        "MinArea":5*10,#Unit:mm2
        "MinBridgeLength":5,#Unit:mm
        "RMax":110, # the max radius of the arcs.
        
        #Special cooling to prevent warping:
        "aboveArcsFanSpeed":25, #0->255, 255=100%
        "aboveArcsInfillPrintSpeed":10*60, # Unit :mm/min
        "aboveArcsPerimeterFanSpeed":25, #0->255, 255=100%
        "aboveArcsPerimeterPrintSpeed":3*60, #Unit: mm/min
        "applyAboveFanSpeedToWholeLayer":True,
        "CoolingSettingDetectionDistance":5, #if the gcode line is closer than this distance to an infill polygon the cooling settings will be applied. Unit:mm
        "specialCoolingZdist":3, #use the special cooling XX mm above the arcs.

        #advanced Settings, you should not need to touch these.
        "ArcExtrusionMultiplier":1.35,
        "ArcSlowDownBelowThisDuration":3,# Arc Time below this Duration =>slow down, Unit: sec
        "ArcWidth":gCodeSettingDict.get("nozzle_diameter")*0.95, #change the spacing between the arcs,should be nozzle_diameter
        "ArcFanSpeed":255,#cooling to full blast=255
        "CornerImportanceMultiplier":0.2, # Startpoint for Arc generation is chosen close to the middle of the StartLineString and at a corner. Higher=>Cornerselection more important.
        "DistanceBetweenPointsOnStartLine":0.1,#used for redestribution, if start fails.
        "GCodeArcPtMinDist":0.1, # min Distance between points on the Arcs to for seperate GCode Command. Unit:mm
        "ExtendArcDist":1.0, # extend Arcs tangentially for better bonding bewteen them, only end-piece affected(yet), Unit:mm
        "HilbertFillingPercentage":100, # infillpercentage of the massive layers with special cooling. Uses Hilbert Curve, works not quite right yet.
        "HilbertInfillExtrusionMultiplier":1.05, 
        "HilbertTravelEveryNSeconds":6, # when N seconds are driven it will continue printing somewhere else (very rough approx).
        "MinStartArcs":2, # how many arcs shall be generated in first step
        "PointsPerCircle":80, # each Arc starts as a discretized circle. Higher will slow down the code but give more accurate results for the arc-endings. 
        "SafetyBreak_MaxArcNumber":2000, #max Number of Arc Start Points. prevents While loop form running for ever.
        "WarnBelowThisFillingPercentage":90, # fill the overhang at least XX%, else send a warning. Easier detection of errors in small/delicate areas. Unit:Percent
        "UseLeastAmountOfCenterPoints":True, # always generates arcs until rMax is reached, divide the arcs into pieces in needed. reduces the amount of centerpoints.
    
        #settings for easier debugging:
        "plotStart":False, # plot the detected geoemtry in the prev Layer and the StartLine for Arc-Generation, use for debugging
        "plotArcsEachStep":False, #plot arcs for every filled polygon. use for debugging
        "plotArcsFinal":False, #plot arcs for every filled polygon, when completely filled. use for debugging
        "plotDetectedInfillPoly":False, # plot each detected overhang polygon, use for debugging.
        "plotEachHilbert":False,
        "PrintDebugVerification":False
        }
    gCodeSettingDict.update(AddManualSettingsDict)
    return gCodeSettingDict

################################# MAIN FUNCTION #################################
#################################################################################    
#at the top, for better reading
def main(gCodeFileStream,path2GCode,skipInput)->None:
    '''Here all the work is done, therefore it is much to long.'''
    gCodeLines=gCodeFileStream.readlines()
    gCodeSettingDict=readSettingsFromGCode2dict(gCodeLines)
    parameters=makeFullSettingDict(gCodeSettingDict)
    if not checkforNecesarrySettings(gCodeSettingDict):
        warnings.warn("Incompatible Settings used!")
        input("Can not run script, gcode unmodified. Press enter to close.")
        raise ValueError("Incompatible Settings used!") 
    layerobjs=[]
    gcodeWasModified=False
    if gCodeFileStream:
        layers=splitGCodeIntoLayers(gCodeLines)
        gCodeFileStream.close()
        print("layers:",len(layers))
        lastfansetting=0 # initialize variable
        for idl,layerlines in enumerate(layers):
            layer=Layer(layerlines,parameters,idl)
            layer.addZ()
            layer.addHeight()
            lastfansetting=layer.spotFanSetting(lastfansetting)
            layerobjs.append(layer)   
        for idl,layer in enumerate(layerobjs):
            modify=False 
            if idl<1:
                continue # no overhangs in the first layer and dont mess with the setup
            else:
                layer.extract_features()
                layer.spotBridgeInfill()
                layer.makePolysFromBridgeInfill(extend=parameters.get("ExtendIntoPerimeter",1))
                layer.polys=layer.mergePolys()
                layer.verifyinfillpolys()    

                #ARC GENERATION
                if layer.validpolys:
                    modify=True
                    gcodeWasModified=True
                    print(f"overhang found layer {idl}:",len(layer.polys))
                    #set special cooling settings for the follow up layers
                    maxZ=layer.z+parameters.get("specialCoolingZdist")
                    idoffset=1
                    currZ=layer.z
                    while currZ<=maxZ and idl+idoffset<=len(layerobjs)-1:
                        currZ=layerobjs[idl+idoffset].z
                        layerobjs[idl+idoffset].oldpolys.extend(layer.validpolys)
                        idoffset+=1

                    #make Startpoint form previous layer    
                    prevLayer=layerobjs[idl-1]
                    prevLayer.makeExternalPerimeter2Polys()
                    arcOverhangGCode=[]  
                    for poly in layer.validpolys:
                        #make parameters more readable
                        MaxDistanceFromPerimeter=parameters.get("MaxDistanceFromPerimeter") # how much 'bumpiness' you accept in the outline. Lower will generate more small arcs to follow the perimeter better (corners!). Good practice: 2 perimeters+ threshold of 2width=minimal exact touching (if rMin satisfied)
                        rMax=parameters.get("RMax",15)
                        pointsPerCircle=parameters.get("PointsPerCircle",80)
                        arcWidth=parameters.get("ArcWidth")
                        rMin=parameters.get("ArcCenterOffset")+arcWidth/1.5
                        rMinStart=parameters.get("nozzle_diameter")
                        #initialize
                        finalarcs=[]
                        arcs=[]
                        arcs4gcode=[]
                        #find StartPoint and StartLineString
                        startLineString,boundaryWithOutStartLine=prevLayer.makeStartLineString(poly,parameters)
                        if startLineString is None:
                            warnings.warn("Skipping Polygon because to StartLine Found")
                            continue
                        startpt=getStartPtOnLS(startLineString,parameters)
                        remainingSpace=poly
                        #plot_geometry(thresholdedpoly)
                        #plot_geometry(startLineString,'m')
                        #plot_geometry(startpt,'r')
                        #plt.axis('square')
                        #plt.show()
                        #first step in Arc Generation
                        
                        concentricArcs=generateMultipleConcentricArcs(startpt,rMinStart,rMax,boundaryWithOutStartLine,remainingSpace,parameters)
                        #print(f"number of concentric arcs generated:",len(concentricArcs))
                        if len(concentricArcs)<parameters.get("MinStartArcs"): 
                            #possibly bad chosen startpt, errorhandling:
                            startpt=getStartPtOnLS(redistribute_vertices(startLineString,0.1),parameters)
                            concentricArcs=generateMultipleConcentricArcs(startpt,rMinStart,rMax,boundaryWithOutStartLine,remainingSpace,parameters)
                            if len(concentricArcs)<parameters.get("MinStartArcs"):#still insuff start: try random
                                print(f"Layer {idl}: Using random Startpoint")
                                for idr in range(10):
                                    startpt=getStartPtOnLS(startLineString,parameters,choseRandom=True)
                                    concentricArcs=generateMultipleConcentricArcs(startpt,rMinStart,rMax,boundaryWithOutStartLine,remainingSpace,parameters)
                                    if len(concentricArcs)>=parameters.get("MinStartArcs"):
                                        break
                                if len(concentricArcs)<parameters.get("MinStartArcs"):    
                                    for idr in range(10):
                                        startpt=getStartPtOnLS(redistribute_vertices(startLineString,0.1),parameters,choseRandom=True)
                                        concentricArcs=generateMultipleConcentricArcs(startpt,rMinStart,rMax,boundaryWithOutStartLine,remainingSpace,parameters)    
                                        if len(concentricArcs)>=parameters.get("MinStartArcs"):
                                            break              
                                if len(concentricArcs)<parameters.get("MinStartArcs"):        
                                    warnings.warn("Initialization Error: no concentric Arc could be generated at startpoints, moving on")
                                    continue
                        arcBoundarys=getArcBoundarys(concentricArcs)
                        finalarcs.append(concentricArcs[-1]) 
                        for arc in concentricArcs: 
                            remainingSpace=remainingSpace.difference(arc.poly.buffer(1e-2))
                            arcs.append(arc)
                        for arcboundary in arcBoundarys:    
                            arcs4gcode.append(arcboundary)
  
                        #start bfs (breadth first search algorithm) to fill the remainingspace
                        idx=0
                        safetyBreak=0
                        triedFixing=False
                        while idx<len(finalarcs):
                            sys.stdout.write("\033[F") #back to previous line 
                            sys.stdout.write("\033[K") #clear line 
                            print("while executed:",idx, len(finalarcs))#\r=Cursor at linestart
                            curArc=finalarcs[idx]
                            if curArc.poly.geom_type=="MultiPolygon":
                                farthestPointOnArc,longestDistance,NearestPointOnPoly=get_farthest_point(curArc.poly.geoms[0],poly,remainingSpace)
                            else:
                                farthestPointOnArc,longestDistance,NearestPointOnPoly=get_farthest_point(curArc.poly,poly,remainingSpace)
                            if not farthestPointOnArc or longestDistance<MaxDistanceFromPerimeter:#no more pts on arc
                                idx+=1 #go to next arc
                                continue
                            startpt=move_toward_point(farthestPointOnArc,curArc.center,parameters.get("ArcCenterOffset",2))
                            concentricArcs=generateMultipleConcentricArcs(startpt,rMin,rMax,poly.boundary,remainingSpace,parameters)
                            arcBoundarys=getArcBoundarys(concentricArcs)
                            #print(f"number of concentric arcs generated:",len(concentricArcs))
                            if len(concentricArcs)>0:
                                for arc in concentricArcs: 
                                    remainingSpace=remainingSpace.difference(arc.poly.buffer(1e-2))
                                    arcs.append(arc)
                                finalarcs.append(concentricArcs[-1])
                                for arcboundary in arcBoundarys:    
                                    arcs4gcode.append(arcboundary)
                            else:
                                idx+=1 # no possible concentric arcs found= arc complete, proceed to next
                            safetyBreak+=1
                            if safetyBreak>parameters.get("SafetyBreak_MaxArcNumber",2000):
                                break
                            if parameters.get("plotArcsEachStep"):
                                plt.title(f"Iteration {idx}, Total No Start Points: {len(finalarcs)}, Total No Arcs: {len(arcs)}")
                                plot_geometry(startLineString,'r')
                                plot_geometry([arc.poly for arc in arcs],changecolor=True)
                                plot_geometry(remainingSpace,'g',filled=True)
                                plot_geometry(startpt,"r")
                                plt.axis('square')
                                plt.show()
                                
                            if len(finalarcs)==1 and idx==1 and remainingSpace.area/poly.area*100>50 and not triedFixing:
                                #error handling: the arc-generation got stuck at a thight spot during startup. Automated fix:
                                parameters["ArcCenterOffset"]=0
                                rMin=arcWidth/1.5
                                idx=0
                                triedFixing=True
                                print("the arc-generation got stuck at a thight spot during startup. Used Automated fix:set ArcCenterOffset to 0")
                            if triedFixing and len(finalarcs)==1 and idx==1:
                                print("fix did not work.")    
                        #poly finished
                        remain2FillPercent=remainingSpace.area/poly.area*100
                        if  remain2FillPercent> 100-parameters.get("WarnBelowThisFillingPercentage"):
                            warnings.warn(f"layer {idl}: The Overhang Area is only {100-remain2FillPercent:.0f}% filled with Arcs. Please try again with adapted Parameters: set 'ExtendIntoPerimeter' higher to enlargen small areas. lower the MaxDistanceFromPerimeter to follow the curvature more precise. Set 'ArcCenterOffset' to 0 to reach delicate areas. ")                 
                        if parameters.get("plotArcsFinal"):
                            plt.title(f"Iteration {idx}, Total No Start Points: {len(finalarcs)}, Total No Arcs: {len(arcs)}")
                            plot_geometry(startLineString,'r')
                            plot_geometry([arc.poly for arc in arcs],changecolor=True)
                            plot_geometry(remainingSpace,'g',filled=True)
                            plot_geometry(startpt,"r")
                            plt.axis('square')
                            plt.show()  
                        #generate gcode for arc and insert at the beginning of the layer
                        eStepsPerMM=calcEStepsPerMM(parameters)
                        arcOverhangGCode.append(f"M106 S{np.round(parameters.get('bridge_fan_speed',100)*2.55)}")#turn cooling Fan on at Bridge Setting
                        #for arc in arcs4gcode:
                        #    plot_geometry(arc)
                        #    plot_geometry(Point(arc.coords[0]))
                        #plt.axis('square')
                        #plt.show()
                        for ida,arc in enumerate(arcs4gcode):
                            if not arc.is_empty:    
                                arcGCode=arc2GCode(arcline=arc,eStepsPerMM=eStepsPerMM,arcidx=ida)
                                arcOverhangGCode.append(arcGCode)

                #apply special cooling settings:    
                if len(layer.oldpolys)>0:
                    modify=True
                    print("oldpolys found in layer:",idl)
                    layer.spotSolidInfill()
                    layer.makePolysFromSolidInfill(extend=parameters.get("ExtendIntoPerimeter"))
                    layer.solidPolys=layer.mergePolys(layer.solidPolys)
                    allhilbertpts=[]
                    for poly in layer.solidPolys:
                        hilbertpts=layer.createHilbertCurveInPoly(poly)
                        allhilbertpts.extend(hilbertpts)
                        if parameters.get("plotEachHilbert"):
                            plot_geometry(hilbertpts,changecolor=True)
                            plot_geometry(layer.solidPolys)
                            plt.title("Debug")
                            plt.axis('square')
                            plt.show()
                if modify:
                    modifiedlayer=Layer([],parameters,idl) # copy the other infos if needed: future to do
                    isInjected=False
                    hilbertIsInjected=False
                    curPrintSpeed="G1 F600"
                    messedWithSpeed=False
                    messedWithFan=False
                    layer.prepareDeletion(featurename="Bridge",polys=layer.validpolys)
                    if len(layer.oldpolys)>0:
                        layer.prepareDeletion(featurename=":Solid",polys=layer.oldpolys)
                    #print("FEATURES:",[(f[0],f[2]) for f in layer.features])
                    injectionStart=None
                    print("modifying GCode")
                    for idline,line in enumerate(layer.lines):
                        if layer.validpolys:
                            if ";TYPE" in line and not isInjected:#inject arcs at the very start
                                injectionStart=idline
                                modifiedlayer.lines.append(";TYPE:Arc infill\n")
                                modifiedlayer.lines.append(f"M106 S{parameters.get('ArcFanSpeed')}\n")
                                for overhangline in arcOverhangGCode:
                                    for arcline in overhangline:
                                        for cmdline in arcline:
                                            modifiedlayer.lines.append(cmdline)
                                isInjected=True
                                #add restored pre-injected tool position
                                for id in reversed(range(injectionStart)):
                                    if "X" in layer.lines[id]:
                                        modifiedlayer.lines.append(layer.lines[id])
                                        break
                        if layer.oldpolys:
                            if ";TYPE" in line and not hilbertIsInjected:# startpoint of solid infill: print all hilberts from here.
                                hilbertIsInjected=True
                                injectionStart=idline
                                modifiedlayer.lines.append(";TYPE:Solid infill\n")
                                modifiedlayer.lines.append(f"M106 S{parameters.get('aboveArcsFanSpeed')}\n")
                                hilbertGCode=hilbert2GCode(allhilbertpts,parameters,layer.height)
                                modifiedlayer.lines.extend(hilbertGCode)
                                #add restored pre-injected tool position
                                for id in reversed(range(injectionStart)):
                                    if "X" in layer.lines[id]:
                                        modifiedlayer.lines.append(layer.lines[id])
                                        break
                        if "G1 F" in line.split(";")[0]:#special block-speed-command
                            curPrintSpeed=line    
                        if layer.exportThisLine(idline):
                            if layer.isClose2Bridging(line,parameters.get("CoolingSettingDetectionDistance")):
                                if not messedWithFan:
                                    modifiedlayer.lines.append(f"M106 S{parameters.get('aboveArcsFanSpeed')}\n")
                                    messedWithFan=True
                                modline=line.strip("\n")+ f" F{parameters.get('aboveArcsPerimeterPrintSpeed')}\n"     
                                modifiedlayer.lines.append(modline)
                                messedWithSpeed=True
                            else:
                                if messedWithFan and not parameters.get("applyAboveFanSpeedToWholeLayer"):
                                    modifiedlayer.lines.append(f"M106 S{layer.fansetting:.0f}\n")
                                    messedWithFan=False
                                if messedWithSpeed:
                                    modifiedlayer.lines.append(curPrintSpeed)
                                    messedWithSpeed=False
                                modifiedlayer.lines.append(line)
                    if messedWithFan:
                        modifiedlayer.lines.append(f"M106 S{layer.fansetting:.0f}\n")
                        messedWithFan=False        
                    layerobjs[idl]=modifiedlayer  # overwrite the infos
    if gcodeWasModified:
        f=open(path2GCode,"w")
        print("overwriting file")
        for layer in layerobjs:
            f.writelines(layer.lines)
        f.close()   
    else:
        print(f"Analysed {len(layerobjs)} Layers, but no matching overhangs found->no arcs generated. If unexpected: look if restricting settings like 'minArea' or 'MinBridgeLength' are correct.")     
    #os.startfile(path2GCode, 'open')
    print("Script execution complete.")
    if not skipInput:
        input("Press enter to exit.")

################################# HELPER FUNCTIONS GCode->Polygon #################################
###################################################################################################

def getFileStreamAndPath(read=True):
    if len(sys.argv) != 2:
        print("Usage: python3 ex1.py <filename>")
        sys.exit(1)
    filepath = sys.argv[1]
    try:
        if read:
            f = open(filepath, "r")
        else:
            f=open(filepath, "w")    
        return f,filepath
    except IOError:
        input("File not found.Press enter.")
        sys.exit(1)
        
def splitGCodeIntoLayers(gcode:list)->list:
    gcode_list = []
    buff=[]
    for linenumber,line in enumerate(gcode):
        if ";LAYER_CHANGE" in line:
            gcode_list.append(buff)
            buff=[]
            buff.append(line)
        else:
            buff.append(line)
    gcode_list.append(buff)  #catch last layer
    print("last read linenumber:",linenumber)            
    return gcode_list
            
def getPtfromCmd(line:str)->Point:
    x=None
    y=None
    line=line.split(";")[0]
    cmds=line.split(" ")
    for c in cmds:
        if "X" in c:
            x=float(c[1:])
        elif "Y" in c:
            y=float(c[1:])
    if (x is not None) and (y is not None):
        p=Point(x,y)
    else:
        p=None    
    return p        

def makePolygonFromGCode(lines:list)->Polygon:
    pts=[]
    for line in lines:
        if ";WIPE" in line:
            break
        if "G1" in line:
            p=getPtfromCmd(line)
            if p:
                pts.append(p)
    if len(pts)>2:
        return Polygon(pts)
    else:
        #print("invalid poly: not enough pts")
        return None  

################################# CLASSES #################################
###########################################################################
   
class Layer():
    def __init__(self,lines:list=[],kwargs:dict={},layernumber:int=-1)->None:
        self.lines=lines
        self.layernumber=layernumber
        self.z=kwargs.get("z",None)
        self.polys=[]
        self.validpolys=[]
        self.extPerimeterPolys=[]
        self.binfills=[]
        self.features=[]
        self.oldpolys=[]
        self.dontPerformPerimeterCheck=kwargs.get('notPerformPerimeterCheck',False)
        self.deleteTheseInfills=[]
        self.deletelines=[]
        self.associatedIDs=[]
        self.sinfills=[]
        self.parameters=kwargs
        self.lastP=None
    def extract_features(self)->None:
        buff=[]
        currenttype=""
        start=0
        for idl,line in enumerate(self.lines):
            if ";TYPE:" in line:
                if currenttype:
                    self.features.append([currenttype,buff,start])
                    buff=[]
                    start=idl                        
                currenttype=line
            else:
                buff.append(line)  
        self.features.append([currenttype,buff,start])# fetch last one
    def addZ(self,z:float=None)->None:
        if z:
            self.z=z
        else:
            for l in self.lines:
                cmd=l.split(";")[0] # work only on the command itself
                if "G1" in cmd and "Z" in cmd:
                    cmds=cmd.split(" ")
                    for c in cmds:        
                        if "Z" in c:
                            self.z=float(c[1:])
                            return
    def addHeight(self):
        for l in self.lines:
            if ";HEIGHT" in l:
                h=l.split(":")
                self.height=float(h[-1])
                return
        warnings.warn(f"Layer {self.layernumber}: no height found, using layerheight default!")
        self.height=self.parameters.get("layer_height")         
    def getRealFeatureStartPoint(self,idf:int)->Point:
        """ since GCode only stores destination of the move, the origin of the first move has to be included.""" 
        if idf<1:
            return None
        lines=self.features[idf-1][1]
        for line in reversed(lines):
            if "G1" in line:
                return getPtfromCmd(line)

    def makeExternalPerimeter2Polys(self)->None:
        extPerimeterIsStarted=False
        for idf,fe in enumerate(self.features):
            ftype=fe[0]
            lines=fe[1]
            
            if "External" in ftype or ("Overhang" in ftype and extPerimeterIsStarted) or ("Overhang" in ftype and self.dontPerformPerimeterCheck): #two different types of perimeter to for a poly: external perimeter and overhang perimeter + option for manual errorhandling, when there is no feature "external"
                if not extPerimeterIsStarted:
                    linesWithStart=[]
                    if idf>1:
                        pt=self.getRealFeatureStartPoint(idf)
                        if type(pt)==type(Point):
                            linesWithStart.append(p2GCode(pt))
                        else:
                            warnings.warn(f"Layer {self.layernumber}: Could not fetch real StartPoint.")
                linesWithStart=linesWithStart+lines
                extPerimeterIsStarted=True
            if (idf==len(self.features)-1 and extPerimeterIsStarted) or (extPerimeterIsStarted and not ("External" in ftype or "Overhang" in ftype)) :#finish the poly if end of featurelist or different feature
                poly=makePolygonFromGCode(linesWithStart)
                if poly:
                    self.extPerimeterPolys.append(poly) 
                extPerimeterIsStarted=False   
    def makeStartLineString(self,poly:Polygon,kwargs:dict={}):
        if not self.extPerimeterPolys:
            self.makeExternalPerimeter2Polys()
        if len(self.extPerimeterPolys)<1:
            warnings.warn(f"Layer {self.layernumber}: No ExternalPerimeterPolys found in prev Layer")
            return None,None   
        for ep in self.extPerimeterPolys:
            ep=ep.buffer(1e-2)# avoid self intersection error
            if ep.intersects(poly):
                startArea=ep.intersection(poly)
                startLineString=startArea.boundary.intersection(poly.boundary.buffer(1e-2))
                if startLineString.is_empty:
                    if poly.contains(startArea):#if inside no boundarys can overlap.
                        startLineString=startArea.boundary
                        boundaryLineString=poly.boundary
                        if startLineString.is_empty:#still empty? unlikely to happen       
                            plt.title("StartLineString is None")
                            plot_geometry(poly,'b')
                            plot_geometry(startArea,filled=True)
                            plot_geometry([ep for ep in self.extPerimeterPolys])  
                            plt.legend(["currentLayerPoly","StartArea","prevLayerPoly"])
                            plt.axis('square')
                            plt.show()  
                            warnings.warn(f"Layer {self.layernumber}: No Intersection in Boundary,Poly+ExternalPoly")
                            return None,None
                else:    
                    boundaryLineString=poly.boundary.difference(startArea.boundary.buffer(1e-2))
                #print("STARTLINESTRING TYPE:",startLineString.geom_type)  
                if kwargs.get("plotStart"):
                    print("Geom-Type:",poly.geom_type)
                    plot_geometry(poly,color="b")
                    plot_geometry(ep,'g')
                    plot_geometry(startLineString,color="m")
                    plt.title("Start-Geometry")
                    plt.legend(["Poly4ArcOverhang","External Perimeter prev Layer","StartLine for Arc Generation"])
                    plt.axis('square')
                    plt.show()  
                return startLineString,boundaryLineString
        #end of for loop, and no intersection found        
        plt.title("no intersection with prev Layer Boundary")
        plot_geometry(poly,'b')
        plot_geometry([ep for ep in self.extPerimeterPolys])  
        plt.legend(["currentLayerPoly","prevLayerPoly"])
        plt.axis('square')
        plt.show()  
        warnings.warn(f"Layer {self.layernumber}: No intersection with prevLayer External Perimeter detected") 
        return None,None

    def mergePolys(self,thesepolys:list=None)-> list:
        if not thesepolys:
            thesepolys=self.polys
        mergedPolys = unary_union(thesepolys)
        #print("Merged Geometry Type:",mergedPolys.geom_type)
        if mergedPolys.geom_type=="Polygon":
            thesepolys=[mergedPolys]
        elif mergedPolys.geom_type=="MultiPolygon" or mergedPolys.geom_type=="GeometryCollection":
            thesepolys=[poly for poly in mergedPolys.geoms] 
        return thesepolys
    def spotFeaturePoints(self,featureName:str,splitAtWipe=False,includeRealStartPt=False, splitAtTravel=False)->list:
        parts=[]
        for idf,fe in enumerate(self.features):
            ftype=fe[0]
            lines=fe[1]
            start=fe[2]
            pts=[]
            isWipeMove=False
            travelstr=f"F{self.parameters.get('travel_speed')*60}"
            if featureName in ftype:
                if includeRealStartPt and idf>0:
                    sp=self.getRealFeatureStartPoint(idf)
                    if sp:pts.append(sp)       
                for line in lines:
                    if "G1" in line and (not isWipeMove):
                        if (not "E" in line) and travelstr in line and splitAtTravel:
                            #print(f"Layer {self.layernumber}: try to split feature. No. of pts before:",len(pts))
                            if len(pts)>=2:#make at least 1 ls
                                parts.append(pts)
                                pts=[]# update self.features... TODO
                        elif "E" in line:     #maybe fix error of included travel moves? 
                            p=getPtfromCmd(line)
                            if p:
                                pts.append(p)
                    if 'WIPE_START' in line:
                        isWipeMove=True
                        if splitAtWipe:
                            parts.append(pts)
                            pts=[]
                    if 'WIPE_END' in line:
                        isWipeMove=False                  
                if len(pts)>1:#fetch last one
                    parts.append(pts)           
        return parts                     
    def spotSolidInfill(self)->None:
        parts=self.spotFeaturePoints("Solid infill",splitAtTravel=True)
        for infillpts in parts:
            if self.verifySolidInfillPts(infillpts):
                self.sinfills.append(LineString(infillpts))
    def makePolysFromSolidInfill(self,extend:float=1)->None:
        self.solidPolys=[]
        for sInfill in self.sinfills:
            infillPoly=sInfill.buffer(extend)
            self.solidPolys.append(infillPoly)
            if self.parameters.get("plotDetectedSolidInfillPoly"):
                plot_geometry(infillPoly)
                plot_geometry(sInfill,"g")
                plt.axis('square')
                plt.show()
    def verifySolidInfillPts(self,infillpts:list)->bool:
        '''Verify SollidInfillPts by checking if >=1 of the Points is inside the desired polygon-locations.'''
        for p in infillpts:
                for poly in self.oldpolys:
                    if poly.contains(p):
                        return True          
        return False   

    def spotBridgeInfill(self)->None:
        parts=self.spotFeaturePoints("Bridge infill",splitAtTravel=True)
        for idf,infillpts in enumerate(parts):
            self.binfills.append(BridgeInfill(infillpts))
    def makePolysFromBridgeInfill(self,extend:float=1)->None:
        for bInfill in self.binfills:
            infillPts=bInfill.pts
            infillLS=LineString(infillPts)
            infillPoly=infillLS.buffer(extend)
            self.polys.append(infillPoly)
            self.associatedIDs.append(bInfill.id)
            if self.parameters.get("plotDetectedInfillPoly"):
                plot_geometry(infillPoly)
                plot_geometry(infillLS,"g")
                plt.axis('square')
                plt.show()
    def getOverhangPerimeterLineStrings(self):
        parts=self.spotFeaturePoints("Overhang perimeter",includeRealStartPt=True)
        if parts:
            return [LineString(pts) for pts in parts]
        else:
            return []    
    def verifyinfillpolys(self,minDistForValidation:float=0.5)->None:
        '''Verify a poly by measuring the distance to any overhang parameters. Valid if measuredDist<minDistForValidation'''
        overhangs=self.getOverhangPerimeterLineStrings()
        if len(overhangs)>0:
            if self.parameters.get("PrintDebugVerification"):print(f"Layer {self.layernumber}: {len(overhangs)} Overhangs found")
            allowedSpacePolygon=self.parameters.get("AllowedSpaceForArcs")
            if not allowedSpacePolygon:
                input(f"Layer {self.layernumber}: no allowed space Polygon provided to layer obj, unable to run script. Press Enter.")
                raise ValueError(f"Layer {self.layernumber}: no allowed space Polygon provided to layer obj")
            if self.parameters.get("PrintDebugVerification"):print("No of Polys:",len(self.polys))    
            for idp,poly in enumerate(self.polys):
                if not poly.is_valid:
                    if self.parameters.get("PrintDebugVerification"):print(f"Layer {self.layernumber}: Poly{idp} is (shapely-)invalid")
                    continue
                if (not allowedSpacePolygon.contains(poly)) and self.parameters.get("CheckForAllowedSpace"):
                    if self.parameters.get("PrintDebugVerification"):print(f"Layer {self.layernumber}: Poly{idp} is not in allowedSpacePolygon")
                    continue
                if poly.area<self.parameters.get("MinArea"):
                    if self.parameters.get("PrintDebugVerification"):print(f"Layer {self.layernumber}: Poly{idp} has to little area: {poly.area:.2f}")
                    continue               
                for ohp in overhangs:
                    if poly.distance(ohp)<minDistForValidation:
                        if ohp.length>self.parameters.get("MinBridgeLength"):
                            self.validpolys.append(poly)
                            self.deleteTheseInfills.append(idp)
                            break
                if self.parameters.get("PrintDebugVerification"):print(f"Layer {self.layernumber}: Poly{idp} is not close enough to overhang perimeters")        

    
    def prepareDeletion(self,featurename:str="Bridge",polys:list=None)->None:
        if not polys:
            polys=self.validpolys
        for idf,fe in enumerate(self.features):
            ftype=fe[0]
            lines=fe[1]
            start=fe[2]
            deleteThis=False
            if featurename in ftype:
                for poly in polys:
                    for line in lines:
                        p=getPtfromCmd(line)
                        if p:
                            if poly.contains(p):
                                deleteThis=True
                                break
                        if deleteThis:
                            break 
                if deleteThis:           
                    if idf<len(self.features)-1:
                        end=self.features[idf+1][2]-1 # TODO: prevent deletion of last travel move.
                    else:
                        end=len(self.lines) 
                    self.deletelines.append([start,end])
    def exportThisLine(self,linenumber:int)->bool:
        export=True
        if len(self.deletelines)>0:
            for d in self.deletelines:
                if linenumber>=d[0] and linenumber<=d[1]:
                    export=False
        return export            

    def createHilbertCurveInPoly(self,poly:Polygon):
        print("making hilbert surface")
        dimensions=2
        w=self.parameters.get("solid_infill_extrusion_width")*2
        a=self.parameters.get("HilbertFillingPercentage")/100
        mmBetweenTravels=(self.parameters.get("aboveArcsInfillPrintSpeed")/60)*self.parameters.get("HilbertTravelEveryNSeconds")
        minX, minY, maxX, maxY=poly.bounds
        lx=maxX-minX
        ly=maxY-minY
        l=max(lx,ly)
        #Iterationcount Math explained: 
        # startpoint: l/w=number of needed segments. segments=2**p-1, where p =iterationcount>=1. Solved for iterationcount
        iterationCount=int(np.ceil(np.log((a*l+w)/w)/np.log(2))) # + applied ceiling function
        scale=l/(2**iterationCount-1)/a
        maxidx=int(2**(dimensions* iterationCount) - 1)
        locs = decode(np.arange(maxidx), 2, iterationCount)# hilbertidx->(x,y) first argument: idx, second: dimensions, third: bits per dim
        x=locs[:,0]*scale+minX
        y=locs[:,1]*scale+minY
        hilbertPointsRaw=[[xi,yi] for xi,yi in zip(x.tolist(),y.tolist())]
        noEl=int(np.ceil(mmBetweenTravels/scale))
        buff=[]
        compositeList=[]
        #divide in subset of n elements and shuffle them to prevent localized overheating.
        for el in hilbertPointsRaw:
            p=Point(el)
            if p.within(poly):
                buff.append(p)
            else:
                if len(buff)>5:#neglegt very small pieces
                    if len(buff)>noEl*1.7:
                        compositeList.extend([buff[x:x+noEl] for x in range(0, len(buff),noEl)])
                    else:    
                        compositeList.append(buff)
                buff=[]#delete single pts if there.
        if len(buff)>5:
            compositeList.append(buff) #catch last one
        random.shuffle(compositeList)
        return compositeList
    def isClose2Bridging(self,line:str,minDetectionDistance:float=3):
        if not "G1" in line:
            return False
        p=getPtfromCmd(line)
        if not p:
            return False
        if not self.lastP:
            self.lastP=Point(p.x-0.01,p.y-0.01)    
        ls=LineString([p,self.lastP])
        self.lastP=p
        for poly in self.oldpolys:
            if ls.distance(poly)<minDetectionDistance:
                return True
        return False        
    def spotFanSetting(self,lastfansetting:float):
        for line in self.lines:
            if "M106" in line.split(";")[0]:
                svalue=line.strip("\n").split(";")[0].split(" ")[1]
                self.fansetting=float(svalue[1:])
                return self.fansetting
        self.fansetting=lastfansetting
        return lastfansetting        



            
class Arc():
    def __init__(self,center:Point,r:float,kwargs:dict={}) -> None:
        self.center=center
        self.r=r
        self.pointsPerCircle=kwargs.get("PointsPerCircle",80)
        self.parameters=kwargs
    def setPoly(self,poly:Polygon)->None:
        self.poly=poly    
    def extractArcBoundary(self):
        circ=create_circle(self.center,self.r,self.pointsPerCircle)    
        trueArc=self.poly.boundary.intersection(circ.boundary.buffer(1e-2))
        if trueArc.geom_type=='MultiLineString':
            merged=linemerge(trueArc)
        elif trueArc.geom_type=='LineString':
            self.arcline=trueArc
            return trueArc
        else:
            #print("Other Geom-Type:",trueArc.geom_type)
            merged=linemerge(MultiLineString([l for l in trueArc.geoms if l.geom_type=='LineString']))
        if merged.geom_type=="LineString":
            self.arcline=merged
            return merged                             
        elif merged.geom_type=="MultiLineString":
            arcList=[]
            for ls in merged.geoms:
                arc=Arc(self.center,self.r,self.parameters)
                arc.arcline=ls
                arcList.append(arc)
            return arcList
        else:
            input("ArcBoundary merging Error.Unable to run script. Press Enter.")
            raise ValueError("ArcBoundary merging Error")
    def generateConcentricArc(self,startpt:Point,remainingSpace:Polygon)->Polygon:
        circ=create_circle(startpt,self.r,self.pointsPerCircle)
        arc=circ.intersection(remainingSpace)
        self.poly=arc
        return arc            

class BridgeInfill():
    def __init__(self,pts=[],id=random.randint(1,1e10)) -> None:
        self.pts=pts
        self.deleteLater=False
        self.id=id

################################# HELPER FUNCITONS Polygon->Arc #################################
################################################################################################# 

def midpoint(p1:Point, p2:Point):
    return Point((p1.x + p2.x)/2, (p1.y + p2.y)/2)

def getStartPtOnLS(ls:LineString,kwargs:dict={},choseRandom:bool=False)->Point:
    if ls.geom_type=="MultiLineString" or ls.geom_type=="GeometryCollection":
        lengths=[]
        for lss in ls.geoms:
            if lss.geom_type=="LineString":
                lengths.append(lss.length)
            else:
                print("Startline Item bizzare Type of geometry:",lss.geom_type)    
                lengths.append(0)      
        lsidx=np.argmax(lengths)
        if not lsidx.is_integer():
            try:
                lsidx=lsidx[0]#if multiple max values: take first occurence
            except:
                print("Exception used for lsidx, should be int:", lsidx)
                lsidx=0
        ls=ls.geoms[lsidx]
    if len(ls.coords)<2:
        warnings.warn("Start LineString with <2 Points invalid")
        input("Can not run script, gcode unmodified. Press Enter")
        raise ValueError("Start LineString with <2 Points invalid")
    if len(ls.coords)==2:
        return midpoint(Point(ls.coords[0]),Point(ls.coords[1]))
    scores=[]
    curLength=0
    pts=[Point(p) for p in ls.coords]
    if choseRandom:
        return random.choice(pts)
    coords=[np.array(p) for p in ls.coords]
    for idp,p in enumerate(pts):
        if idp==0 or idp==len(pts)-1:
            scores.append(0)
            continue
        curLength+=p.distance(pts[idp-1])
        relLength=curLength/ls.length
        lengthscore=1-np.abs(relLength-0.5)#Hat-function: pointscore=1 at relLength=0.5, 0 at start or end.
        v1=coords[idp]-coords[idp-1]
        v2=coords[idp+1]-coords[idp]
        if np.linalg.norm(v1)>0 and np.linalg.norm(v2)>0:#calc angle only for non-zero-vectors
            v1=v1/np.linalg.norm(v1)
            v2=v2/np.linalg.norm(v2)
            anglescore=np.abs(np.sin(np.arccos(np.clip(np.dot(v1, v2), -1.0, 1.0))))#prefer points at corners
            anglescore*=kwargs.get("CornerImportanceMultiplier",1)
            scores.append(lengthscore+anglescore)
        else:
            scores.append(lengthscore)    
    maxIndex=scores.index(max(scores))
    return pts[maxIndex]

def create_circle(p:Point, radius:float, n:int)->Polygon:
    x=p.x
    y=p.y
    return Polygon([[radius*np.sin(theta)+x, radius*np.cos(theta)+y] for theta in np.linspace(0, 2*np.pi - 2*np.pi/n, int(n))])       

def get_farthest_point(arc:Polygon, base_poly:Polygon, remaining_empty_space:Polygon):#function ported from Steven McCulloch
    """
    Find the point on a given arc that is farthest away from the base polygon.
    In other words, the point on which the largest circle can be drawn without going outside the base polygon.
    Parameters
    ----------
    arc: Polygon
        The arc in question
    base_poly: Polygon
        The base polygon
    remaining_empty_space: Polygon
        The polygon representing the space left to be filled in the base polygon        
    Returns
    -------
    farthest_point: Point
        The point on the arc that is farthest away from the base polygon
    longest_distance: float
        How far away the polygon is from the farthest point
    point_on_poly: Point
        The point on the base polygon that is closest to the arc
    """
    longest_distance = -1
    farthest_point = Point([0, 0])
    pointFound=False
    # Handle input for polygons and LineString
    # The first arc begins on a LineString rather than a Polygon
    if arc.geom_type == 'Polygon':
        arc_coords = arc.exterior.coords
    elif arc.geom_type == 'LineString':
        arc_coords = np.linspace(list(arc.coords)[0], list(arc.coords)[1])
    else:
        print('get_farthest_distance: Wrong shape type given',type(arc))
        plt.title("Function get_farthest_point went wrong")
        plot_geometry(base_poly,"b")
        plot_geometry(arc,"r")
        plt.axis('square')
        plt.show()
    # For every point in the arc, find out which point is farthest away from the base polygon
    for p in list(arc_coords):
        distance = Point(p).distance(base_poly.boundary)
        if (distance > longest_distance) and ((remaining_empty_space.buffer(1e-2).contains(Point(p)))):
            longest_distance = distance
            farthest_point = Point(p)
            pointFound = True
    point_on_poly = nearest_points(base_poly, farthest_point)[0]
    if pointFound:
        return farthest_point, longest_distance, point_on_poly 
    else:
        return None, None, None       

def move_toward_point(start_point:Point, target_point:Point, distance:float)->Point:
    """Moves a point a set distance toward another point"""

    # Calculate the direction in which to move
    dx = target_point.x - start_point.x
    dy = target_point.y - start_point.y

    # Normalize the direction
    magnitude = (dx**2 + dy**2)**0.5
    dx /= magnitude
    dy /= magnitude

    # Move the point in the direction of the target by the set distance
    return Point(start_point.x + dx*distance, start_point.y + dy*distance)        

def redistribute_vertices(geom:LineString, distance:float)->LineString:
    if geom.geom_type == 'LineString':
        num_vert = int(round(geom.length / distance))
        if num_vert == 0:
            num_vert = 1
        return LineString(
            [geom.interpolate(float(n) / num_vert, normalized=True)
             for n in range(num_vert + 1)])
    elif geom.geom_type == 'MultiLineString':
        parts = [redistribute_vertices(part, distance) for part in geom.geoms]
        return type(geom)([p for p in parts if not p.is_empty])
    else:
        warnings.warn('unhandled geometry %s', (geom.geom_type,))
        return geom
    
def generateMultipleConcentricArcs(startpt:Point,rMin:float,rMax:float, boundaryLineString:LineString,remainingSpace:Polygon,kwargs={})->list:
    arcs=[]
    r=rMin
    while r<=rMax:
        arcObj=Arc(startpt,r,kwargs=kwargs)
        arc=arcObj.generateConcentricArc(startpt,remainingSpace)
        if arc.intersects(boundaryLineString) and not kwargs.get("UseLeastAmountOfCenterPoints",False):
            break
        arcs.append(arcObj)
        #print("True Arc type:",type(arc4gcode))
        r+=kwargs.get("ArcWidth")
    return arcs

################################# HELPER FUNCTIONS Arc Validation #################################
################################################################################################### 

def getValueBasedColor(val:float, max_val=10)->tuple:
    normalizedVal = val / max_val
    rgb=[0,0,0]
    rgb[0]=min(normalizedVal,1)
    rgb[2]=1-rgb[0]
    return tuple(rgb)

def plot_geometry(geometry, color='black', linewidth=1,**kwargs):
    if type(geometry)==type([]):
        for idx,geo in enumerate(geometry):
            if kwargs.get("changecolor"):
                color=getValueBasedColor(idx,len(geometry))
            plot_geometry(geo,color=color,linewidth=linewidth,kwargs=kwargs)
    elif geometry.geom_type == 'Point':
        x, y = geometry.x, geometry.y
        plt.scatter(x, y, color=color, linewidth=linewidth)        
    elif geometry.geom_type == 'LineString':
        x, y = geometry.xy
        plt.plot(x, y, color=color, linewidth=linewidth)
    elif geometry.geom_type == 'Polygon':
        x, y = geometry.exterior.xy
        plt.plot(x, y, color=color, linewidth=linewidth)
        if kwargs.get("filled"):
            plt.fill(x,y,color=color,alpha=0.8)
        for interior in geometry.interiors:
            x, y = interior.xy
            plt.plot(x, y, color=color, linewidth=linewidth)
            if kwargs.get("filled_holes"):
                plt.fill(x,y,color=color,alpha=0.5)
    elif geometry.geom_type == 'MultiLineString':
        for line in geometry.geoms:
            x, y = line.xy
            plt.plot(x, y, color=color, linewidth=linewidth)
    elif geometry.geom_type == 'MultiPolygon' or geometry.geom_type == "GeometryCollection":
        for polygon in geometry.geoms:
            plot_geometry(polygon,color=color,linewidth=linewidth,kwargs=kwargs)
    else:
        print('Unhandled geometry type: ' + geometry.geom_type)

################################# HELPER FUNCTIONS Arc->GCode #################################
############################################################################################### 

def getArcBoundarys(concentricArcs:list)->list:
    '''Handle arcs composited from multiple parts'''
    boundarys=[]
    for arc in concentricArcs:
        arcLine=arc.extractArcBoundary()
        if type(arcLine)==type([]):
            for arc in arcLine:
                boundarys.append(arc.arcline)
        else:
            boundarys.append(arcLine)
    return boundarys                

def readSettingsFromGCode2dict(gcodeLines:list)->dict:
    gCodeSettingDict={}
    isSetting=False
    for line in gcodeLines:
        if "; prusaslicer_config = begin" in line:
            isSetting=True
            continue
        if isSetting :
            setting=line.strip(";").strip("\n").split("= ")
            if len(setting)==2:
                try:
                    gCodeSettingDict[setting[0].strip(" ")]=literal_eval(setting[1]) # automaticly convert into int,float,...
                except:
                    gCodeSettingDict[setting[0].strip(" ")]=setting[1] # leave the complex settings as strings. They shall be handled individually if necessary 
            else:
                print("unmatching setting:",setting)
    if "%" in str(gCodeSettingDict.get("perimeter_extrusion_width")) : #overwrite Percentage width as suggested by 5axes via github                
        gCodeSettingDict["perimeter_extrusion_width"]=gCodeSettingDict.get("nozzle_diameter")*(float(gCodeSettingDict.get("perimeter_extrusion_width").strip("%"))/100)                 
    return gCodeSettingDict

def checkforNecesarrySettings(gCodeSettingDict:dict)->bool:
    if not gCodeSettingDict.get("use_relative_e_distances"):
        warnings.warn("Script only works with relative e-distances. Change acordingly.")
        return False
    if gCodeSettingDict.get("extrusion_width")<0.001 or gCodeSettingDict.get("perimeter_extrusion_width")<0.001 or gCodeSettingDict.get("solid_infill_extrusion_width")<0.001:
        warnings.warn("Script only works with extrusionwidth and perimeter_extrusion_width and solid_infill_extrusion_width>0. Change acordingly.")
        return False    
    if not gCodeSettingDict.get("overhangs"):
        warnings.warn("Overhang detection disabled. Activate for script success!")
        return False
    if gCodeSettingDict.get("bridge_speed")>5:
        warnings.warn(f"Your Bridging Speed is set to {gCodeSettingDict.get('bridge_speed'):.0f} mm/s. This can cause problems with warping.<=5mm/s is recommended")        
    if gCodeSettingDict.get("infill_first"):
        warnings.warn("Infill is printed before perimeter. This can cause problems with the script.")
    if gCodeSettingDict.get("external_perimeters_first"):
        warnings.warn("External perimeter is printed before inner perimeters. Change for better overhang performance. ")
    if not gCodeSettingDict.get("avoid_crossing_perimeters"):
        warnings.warn("Travel Moves may cross the outline and therefore cause artefacts in arc generation.")    
    return True
def calcEStepsPerMM(settingsdict:dict,layerheight:float=None)->float:
    if layerheight:# case: printing on surface.
        w=settingsdict.get("infill_extrusion_width")
        h=layerheight
        eVol=(w-h)*h+np.pi*(h/2)**2 *settingsdict.get("HilbertInfillExtrusionMultiplier",1)
    else:   #case: bridging, used for arcs. 
        eVol = (settingsdict.get("nozzle_diameter")/2)**2 * np.pi *settingsdict.get("ArcExtrusionMultiplier",1)#printing in midair will result in circular shape. Scource: https://manual.slic3r.org/advanced/flow-math
    if settingsdict.get("use_volumetric_e"):
        return eVol
    else:
        eInMm=eVol/((settingsdict.get("filament_diameter")/2)**2 *np.pi)
        return eInMm

def p2GCode(p:Point,E=0,**kwargs)->str:
    line=f"G1 X{p.x:.4} Y{p.y:.4} "
    line+="E0" if E==0 else f"E{E:.5f}"
    if kwargs.get('F'):
        line+=f" F{kwargs.get('F'):0d}"
    line+='\n'       
    return line  

def retractGCode(retract:bool=True,kwargs:dict={})->str:
    retractDist=kwargs.get("retract_length",1)
    E= -retractDist if retract else retractDist
    return f"G1 E{E} F{kwargs.get('retract_speed',2100)}\n"  

def setFeedRateGCode(F:int)->str:
    return f"G1 F{F}\n"     

def arc2GCode(arcline:LineString,eStepsPerMM:float,arcidx=None,kwargs={})->list:
    GCodeLines=[]
    p1=None
    pts=[Point(p) for p in arcline.coords]
    if len(pts)<2:
        return []
    #plt.plot([p.x for p in pts],[p.y for p in pts])
    #plt.axis('square')
    #plt.show()      
    extDist=kwargs.get("ExtendArcDist",0.5)
    pExtend=move_toward_point(pts[-2],pts[-1],extDist)
    arcPrintSpeed=np.clip(arcline.length/(kwargs.get("ArcSlowDownBelowThisDuration",3))*60,
                            kwargs.get("ArcMinPrintSpeed",1*60),kwargs.get('ArcPrintSpeed',2*60)) # *60 bc unit conversion:mm/s=>mm/min
    for idp,p in enumerate(pts):
        if idp==0:
            p1=p
            GCodeLines.append(f";Arc {arcidx if arcidx else ' '} Length:{arcline.length}\n")
            GCodeLines.append(p2GCode(p,F=kwargs.get('ArcTravelFeedRate',100*60)))#feedrate is mm/min...
            GCodeLines.append(retractGCode(retract=False))
            GCodeLines.append(setFeedRateGCode(arcPrintSpeed))
        else:
            dist=p.distance(p1)
            if dist>kwargs.get("GCodeArcPtMinDist",0.1):
                GCodeLines.append(p2GCode(p,E=dist*eStepsPerMM))
                p1=p
        if idp==len(pts)-1:
            GCodeLines.append(p2GCode(pExtend,E=extDist*eStepsPerMM))#extend arc tangentially for better bonding between arcs
            GCodeLines.append(retractGCode(retract=True))
    return GCodeLines        

def hilbert2GCode(allhilbertpts:list,parameters:dict,layerheight:float):
    hilbertGCode=[]
    eStepsPerMM=calcEStepsPerMM(parameters,layerheight)
    for idc,curvepts in enumerate(allhilbertpts):
        for idp,p in enumerate(curvepts):
            if idp==0:
                hilbertGCode.append(p2GCode(p,F=parameters.get("ArcTravelFeedRate")))
                if idc==0:
                    hilbertGCode.append(retractGCode(False,parameters))
            elif idp==1:
                hilbertGCode.append(p2GCode(p,E=eStepsPerMM*p.distance(lastP), F=parameters.get("aboveArcsInfillPrintSpeed")))
            else:    
                hilbertGCode.append(p2GCode(p,E=eStepsPerMM*p.distance(lastP)))
            lastP=p 
        #finish line       
    hilbertGCode.append(retractGCode(True,parameters))    
    return hilbertGCode 

def _warning(message,category = UserWarning, filename = '', lineno = -1,*args, **kwargs):
    print(f"{filename}:{lineno}: {message}")
warnings.showwarning = _warning

# Get the directory where the script is located
script_dir = os.path.dirname(os.path.abspath(__file__))

# Configure logging to save in the script's directory
log_file_path = os.path.join(script_dir, "z_shift_log.txt")
logging.basicConfig(
    filename=log_file_path,
    filemode="w",
    level=logging.INFO,
    format="%(asctime)s - %(message)s"
)

# Add these constants from nonPlanarInfill.py
DEFAULT_AMPLITUDE = 0.6  # Default Z variation in mm
DEFAULT_FREQUENCY = 1.1  # Default frequency of the sine wave
SEGMENT_LENGTH = 1.0  # Split infill lines into segments of this length (mm)

# Add these helper functions from nonPlanarInfill.py
def segment_line(x1, y1, x2, y2, segment_length):
    """Divide a line into smaller segments."""
    segments = []
    total_length = math.sqrt((x2 - x1)**2 + (y2 - y1)**2)
    num_segments = max(1, int(total_length // segment_length))

    for i in range(num_segments + 1):
        t = i / num_segments
        x = x1 + t * (x2 - x1)
        y = y1 + t * (y2 - y1)
        segments.append((x, y))

    logging.debug(f"Segmented line ({x1}, {y1}) -> ({x2}, {y2}) into {len(segments)} segments.")
    return segments

def reset_modulation_state():
    """Reset parameters for Z-modulation to avoid propagating patterns."""
    global last_sx
    last_sx = 0

def update_layer_bounds(current_z, solid_infill_heights):
    """Update the bounds for non-planar processing based on current Z height."""
    global last_bottom_layer, next_top_layer
    lower_layers = [z for z in solid_infill_heights if z < current_z]
    upper_layers = [z for z in solid_infill_heights if z > current_z]
    if lower_layers:
        last_bottom_layer = max(lower_layers)
    if upper_layers:
        next_top_layer = min(upper_layers)

def process_nonplanar_infill(lines, current_z, amplitude, frequency, solid_infill_heights):
    """Process only the non-planar infill modifications."""
    modified_lines = []
    in_infill = False
    last_bottom_layer = 0
    next_top_layer = float('inf')
    processed_indices = set()

    def update_layer_bounds(current_z):
        nonlocal last_bottom_layer, next_top_layer
        lower_layers = [z for z in solid_infill_heights if z < current_z]
        upper_layers = [z for z in solid_infill_heights if z > current_z]
        if lower_layers:
            last_bottom_layer = max(lower_layers)
        if upper_layers:
            next_top_layer = min(upper_layers)

    for line_num, line in enumerate(lines):
        if line.startswith('G1') and 'Z' in line:
            z_match = re.search(r'Z([-+]?\d*\.?\d+)', line)
            if z_match:
                current_z = float(z_match.group(1))
                update_layer_bounds(current_z)

        if ';TYPE:Internal infill' in line:
            in_infill = True
            modified_lines.append(line)
            continue
        elif line.startswith(';TYPE:'):
            in_infill = False

        if in_infill and line_num not in processed_indices and line.startswith('G1') and 'E' in line:
            processed_indices.add(line_num)
            match = re.search(r'X([-+]?\d*\.?\d+)\s*Y([-+]?\d*\.?\d+)\s*E([-+]?\d*\.?\d+)', line)
            if match:
                x1, y1, e = map(float, match.groups())
                next_line_index = line_num + 1

                if next_line_index < len(lines):
                    next_line = lines[next_line_index]
                    next_match = re.search(r'X([-+]?\d*\.?\d+)\s*Y([-+]?\d*\.?\d+)', next_line)
                    if next_match:
                        x2, y2 = map(float, next_match.groups())
                        segments = segment_line(x1, y1, x2, y2, SEGMENT_LENGTH)

                        distance_to_top = next_top_layer - current_z
                        distance_to_bottom = current_z - last_bottom_layer
                        total_distance = next_top_layer - last_bottom_layer
                        if total_distance > 0:
                            scaling_factor = min(distance_to_top, distance_to_bottom) / total_distance
                        else:
                            scaling_factor = 1.0

                        extrusion_per_segment = e / len(segments)

                        for i, (sx, sy) in enumerate(segments):
                            z_mod = current_z + amplitude * scaling_factor * math.sin(frequency * sx)

                            # Simple correction factor based on segment height difference
                            dz = abs(z_mod - current_z)
                            segment_2d = SEGMENT_LENGTH
                            segment_3d = math.sqrt(segment_2d**2 + dz**2)
                            correction_factor = segment_3d / segment_2d

                            modified_lines.append(
                                f"G1 X{sx:.3f} Y{sy:.3f} Z{z_mod:.3f} "
                                f"E{(extrusion_per_segment * correction_factor):.5f} ; Correction factor: {correction_factor:.3f} Original E: {extrusion_per_segment:.5f}\n"
                            )
                        continue

        modified_lines.append(line)

    return modified_lines

def process_wall_shifting(lines, layer_height, extrusion_multiplier, enable_wall_reorder=True):
    """Process only the wall shifting modifications."""
    current_layer = 0
    current_z = 0.0
    perimeter_type = None
    perimeter_block_count = 0
    inside_perimeter_block = False
    previous_g1_movement = None
    previous_f_speed = None
    z_shift = layer_height * 0.5

    # Add buffers for shifted and non-shifted walls (only used if wall_reorder is enabled)
    shifted_wall_buffer = []
    nonshifted_wall_buffer = []
    current_wall_buffer = []

    total_layers = sum(1 for line in lines if line.startswith(";AFTER_LAYER_CHANGE"))
    modified_lines = []

    for line in lines:
        # Detect layer changes
        if line.startswith("G1 Z"):
            z_match = re.search(r'Z([-\d.]+)', line)
            if z_match:
                current_z = float(z_match.group(1))
                current_layer = int(current_z / layer_height)
                perimeter_block_count = 0  # Reset block counter for new layer
                logging.info(f"Layer {current_layer} detected at Z={current_z:.3f}")
            modified_lines.append(line)
            continue

        # Detect perimeter types from PrusaSlicer comments
        if ";TYPE:External perimeter" in line or ";TYPE:Outer wall" in line:
            if enable_wall_reorder:
                # Output any buffered walls when switching to external perimeter
                if shifted_wall_buffer or nonshifted_wall_buffer:
                    # Output non-shifted walls first
                    for wall in nonshifted_wall_buffer:
                        modified_lines.extend(wall)
                    # Then output shifted walls
                    for wall in shifted_wall_buffer:
                        modified_lines.extend(wall)
                    # Clear buffers
                    shifted_wall_buffer = []
                    nonshifted_wall_buffer = []

            perimeter_type = "external"
            inside_perimeter_block = False
            logging.info(f"External perimeter detected at layer {current_layer}")
            modified_lines.append(line)
        elif ";TYPE:Perimeter" in line or ";TYPE:Inner wall" in line:
            perimeter_type = "internal"
            inside_perimeter_block = False
            if enable_wall_reorder:
                current_wall_buffer = []  # Start a new wall buffer
            logging.info(f"Internal perimeter block started at layer {current_layer}")
            modified_lines.append(line)
        elif ";TYPE:" in line:  # Reset for other types
            if enable_wall_reorder:
                # Output any remaining buffered walls
                if shifted_wall_buffer or nonshifted_wall_buffer:
                    for wall in nonshifted_wall_buffer:
                        modified_lines.extend(wall)
                    for wall in shifted_wall_buffer:
                        modified_lines.extend(wall)
                    shifted_wall_buffer = []
                    nonshifted_wall_buffer = []

            perimeter_type = None
            inside_perimeter_block = False
            modified_lines.append(line)

        # Group lines into perimeter blocks
        elif perimeter_type == "internal" and line.startswith("G1") and "X" in line and "Y" in line and "E" in line:
            # Start a new perimeter block if not already inside one
            if not inside_perimeter_block:
                perimeter_block_count += 1
                inside_perimeter_block = True
                if enable_wall_reorder:
                    current_wall_buffer = []  # Start a new wall buffer

                # Add the cached movement command first
                if previous_g1_movement:
                    if enable_wall_reorder:
                        current_wall_buffer.append(f"{previous_g1_movement};Previous position\n")
                        current_wall_buffer.append(f"G1 F{previous_f_speed:.3f} ; F speed from previous G1 movement\n")


                # Set Z height and determine if wall is shifted
                is_shifted = perimeter_block_count % 2 == 1
                if is_shifted:
                    adjusted_z = current_z + z_shift
                    z_command = f"G1 Z{adjusted_z:.3f} ; Shifted Z for block #{perimeter_block_count}\n"
                else:
                    z_command = f"G1 Z{current_z:.3f} ; Reset Z for block #{perimeter_block_count}\n"

                if enable_wall_reorder:
                    current_wall_buffer.append(z_command)
                else:
                    modified_lines.append(z_command)

            # Process the current line (including extrusion adjustments)
            if is_shifted:
                e_match = re.search(r'E([-\d.]+)', line)
                if e_match:
                    e_value = float(e_match.group(1))
                    original_line = line
                    if current_layer == 1:  # First layer
                        new_e_value = e_value * 1.5  # 50% more extrusion
                        line = re.sub(r'E[-\d.]+', f'E{new_e_value:.5f}', line).strip()
                        line += f" ; Adjusted E for first layer (1.5x), block #{perimeter_block_count}\n"
                    elif current_layer == total_layers - 1:  # Last layer
                        new_e_value = e_value * 0.5  # 50% less extrusion
                        line = re.sub(r'E[-\d.]+', f'E{new_e_value:.5f}', line).strip()
                        line += f" ; Adjusted E for last layer (0.5x), block #{perimeter_block_count}\n"
                    else:  # Regular layers
                        line += f" ; current layer: {current_layer} total layers: {total_layers} \n"
                        new_e_value = e_value * extrusion_multiplier
                        line = re.sub(r'E[-\d.]+', f'E{new_e_value:.5f}', line).strip()
                        line += f" ; Adjusted E for regular layer ({extrusion_multiplier}x), block #{perimeter_block_count}\n"


            if enable_wall_reorder:
                current_wall_buffer.append(line)
            else:
                modified_lines.append(line)



        elif perimeter_type == "internal" and line.startswith("G1") and "X" in line and "Y" in line and "F" in line:
            # End of perimeter block
            if inside_perimeter_block:
                if enable_wall_reorder:
                    current_wall_buffer.append(line)
                    # Add Z reset for shifted blocks
                    if is_shifted:
                        current_wall_buffer.append(f"G1 Z{current_z:.3f} ; Reset Z after shifted block #{perimeter_block_count}\n")
                    # Add completed wall to appropriate buffer
                    if is_shifted:
                        shifted_wall_buffer.append(current_wall_buffer)
                    else:
                        nonshifted_wall_buffer.append(current_wall_buffer)
                else:
                    modified_lines.append(line)
                    if is_shifted:
                        modified_lines.append(f"G1 Z{current_z:.3f} ; Reset Z after shifted block #{perimeter_block_count}\n")
                inside_perimeter_block = False

        elif perimeter_type == "internal" and line.startswith("G1") and "F" in line:  #fix for Fspeed movements inside perimeter blocks
            if enable_wall_reorder:
                current_wall_buffer.append(line)
            else:
                modified_lines.append(line)
        # Cache G1 movements with X and Y coordinates and F speeds
        if line.startswith("G1"):
            if "X" in line and "Y" in line:
                previous_g1_movement = line.strip()
                logging.info(f"Cached G1 movement: {previous_g1_movement}")
            if "F" in line:
                f_match = re.search(r'F([\d.]+)', line)
                if f_match:
                    previous_f_speed = float(f_match.group(1))
                    logging.info(f"Cached F speed: {previous_f_speed}")

        # Add non-wall lines directly to output
        if not inside_perimeter_block and not perimeter_type == "internal":
            modified_lines.append(line)

    return modified_lines

def get_layer_height(gcode_lines):
    """Extract layer height from G-code header comments"""
    for line in gcode_lines:
        if "; layer_height =" in line.lower():
            match = re.search(r'layer_height = (\d*\.?\d+)', line, re.IGNORECASE)
            if match:
                return float(match.group(1))
    return None

def process_gcode(input_file, extrusion_multiplier, enable_nonplanar=False, enable_wall_reorder=True, amplitude=DEFAULT_AMPLITUDE, frequency=DEFAULT_FREQUENCY):
    logging.info("Starting G-code processing")
    logging.info(f"Input file: {input_file}")

    # Read the input G-code
    with open(input_file, 'r') as infile:
        lines = infile.readlines()

    # Get layer height from G-code
    layer_height = get_layer_height(lines)
    if layer_height is None:
        layer_height = 0.2  # Default fallback value
        logging.warning(f"Could not detect layer height from G-code, using default value: {layer_height}mm")
    else:
        logging.info(f"Detected layer height from G-code: {layer_height}mm")

    # First pass: Process non-planar infill if enabled
    if enable_nonplanar:
        logging.info("Processing non-planar infill modifications...")
        solid_infill_heights = []
        current_z = 0.0

        # Collect solid infill heights
        for line in lines:
            if line.startswith('G1') and 'Z' in line:
                z_match = re.search(r'Z([-+]?\d*\.?\d+)', line)
                if z_match:
                    current_z = float(z_match.group(1))
            if ';TYPE:Solid infill' in line:
                solid_infill_heights.append(current_z)
                logging.info(f"Found solid infill at Z={current_z}")

        # Process non-planar infill
        lines = process_nonplanar_infill(lines, current_z, amplitude, frequency, solid_infill_heights)
        logging.info("Non-planar infill processing completed")

    # Second pass: Process wall shifting
    logging.info("Processing wall shifting modifications...")
    modified_lines = process_wall_shifting(lines, layer_height, extrusion_multiplier, enable_wall_reorder)
    logging.info("Wall shifting processing completed")

    # Write the final modified G-code
    with open(input_file, 'w') as outfile:
        outfile.writelines(modified_lines)

    logging.info("G-code processing completed")
    logging.info(f"Log file saved at {log_file_path}")


################################# MAIN EXECUTION #################################
##################################################################################
if __name__=="__main__":
    parser = argparse.ArgumentParser(description="Post-process G-code for Z-shifting, extrusion adjustments, and non-planar infill.")
    parser.add_argument("input_file", help="Path to the input G-code file")
    parser.add_argument("-extrusionMultiplier", type=float, default=1, help="Extrusion multiplier (default: 1.0)")
    parser.add_argument("-nonPlanar", type=int, choices=[0, 1], default=0, help="Enable non-planar infill (0=off, 1=on)")
    parser.add_argument("-wallReorder", type=int, choices=[0, 1], default=1, help="Enable wall reordering (0=off, 1=on)")
    parser.add_argument("-amplitude", type=float, default=DEFAULT_AMPLITUDE, help=f"Amplitude of the Z modulation (default: {DEFAULT_AMPLITUDE})")
    parser.add_argument("-frequency", type=float, default=DEFAULT_FREQUENCY, help=f"Frequency of the Z modulation (default: {DEFAULT_FREQUENCY})")

    # Temporarily parse known args, and pass the rest to the original main function
    args, unknown = parser.parse_known_args()

    # Add the input file to the unknown args to be passed to the original main function
    if args.input_file:
        sys.argv = [sys.argv[0]] + unknown + [args.input_file]
    else:
        sys.argv = [sys.argv[0]] + unknown

    process_gcode(
        input_file=args.input_file,
        extrusion_multiplier=args.extrusionMultiplier,
        enable_nonplanar=bool(args.nonPlanar),
        enable_wall_reorder=bool(args.wallReorder),
        amplitude=args.amplitude,
        frequency=args.frequency,
    )

    gCodeFileStream,path2GCode = getFileStreamAndPath()
    skipInput=False
    if platform.system()!="Windows":
        skipInput=True
    main(gCodeFileStream,path2GCode, skipInput)
