#!/usr/bin/env python3
"""Draw an 18-glyph conceptual schematic from explicit vector primitives.

This is not the 36-site annealing calculation. No input image or existing SVG
is read to generate the figure.
"""
from pathlib import Path
import xml.etree.ElementTree as ET

OUT = Path(__file__).resolve().parent / "outputs"
NS = "http://www.w3.org/2000/svg"
XLINK = "http://www.w3.org/1999/xlink"
ET.register_namespace("", NS)
ET.register_namespace("xlink", XLINK)

# x, y, fixed axis angle (degrees), initial state, nearly-in-plane minority
SITES = [
    (70,218,-8,-1,False), (103,248,7,1,False),
    (133,208,-57,-1,False), (162,187,38,1,False),
    (187,232,2,-1,False), (211,210,-13,1,False),
    (235,272,18,-1,False), (264,239,-31,1,False),
    (291,201,17,-1,False), (319,260,12,1,False),
    (342,221,-19,-1,False), (369,182,27,1,False),
    (393,242,-12,-1,False), (420,221,21,1,False),
    (149,179,68,-1,True), (207,257,91,-1,True),
    (328,195,83,1,True), (276,162,87,-1,True),
]

def element(parent, tag, **attrs):
    return ET.SubElement(parent, f"{{{NS}}}{tag}", {k.replace('_','-'): str(v) for k,v in attrs.items()})

def polygon(parent, points, reference=False):
    attrs = dict(points=points, fill="none" if reference else "#f8fbfe",
                 stroke="#9bb3c9" if reference else "#4f7396", stroke_width=1.8 if reference else 2.1,
                 stroke_linejoin="round")
    if reference:
        attrs["stroke_dasharray"] = "6 6"
    else:
        attrs["fill_opacity"] = ".72"
    return element(parent,"polygon",**attrs)

def path(parent, d, reference=False):
    attrs=dict(d=d, fill="none", stroke="#9bb3c9" if reference else "#4f7396",
               stroke_width=1.8 if reference else 2.1, stroke_linejoin="round")
    if reference: attrs["stroke_dasharray"]="6 6"
    return element(parent,"path",**attrs)

def label(parent,x,y,text,size=24,anchor="middle",bold=False):
    el=element(parent,"text",x=x,y=y,fill="#111",font_family="Helvetica, Arial, sans-serif",
               font_size=size,font_weight=700 if bold else 500,text_anchor=anchor)
    el.text=text

def slab(parent, strained):
    if strained:
        polygon(parent,"6,168 245,80 502,168 260,255",True)
        path(parent,"M6,168 V272 L260,365 L502,272 V168 M245,80 V181 L502,272 M245,181 L6,272",True)
        faces=["28,172 245,96 468,172 260,247", "28,172 260,247 260,357 28,277", "260,247 468,172 468,277 260,357"]
        edges="M245,96 V194 M245,194 L468,277 M245,194 L28,277"
    else:
        faces=["20,170 245,88 486,170 260,253", "20,170 260,253 260,350 20,264", "260,253 486,170 486,264 260,350"]
        edges="M245,88 V184 M245,184 L486,264 M245,184 L20,264"
    for face in faces: polygon(parent,face)
    path(parent,edges)

def panel(root,x,name,strained=False,ordered=False):
    group=element(root,"g",transform=f"translate({x},84)")
    label(group,0,0,name,29,"start",True)
    slab(group,strained)
    glyphs=element(group,"g",transform="translate(10,7) scale(.95,1.035)" if strained else "")
    for sx,sy,angle,state,minor in SITES:
        if ordered: state=-1 if minor else 1
        color="#db5d2c" if state>0 else "#7552a0"
        glyph=element(glyphs,"g",transform=f"translate({sx},{sy}) rotate({angle})",
                      opacity=".38" if minor else "1",fill="none",stroke=color)
        element(glyph,"ellipse",cx=0,cy=0,rx=5.2,ry=14.5,stroke_width=2)
        element(glyph,"path",d="M-4.7,0 H4.7 M0,-13 V13",stroke_width=1.6,stroke_linecap="round")

def main():
    OUT.mkdir(exist_ok=True)
    root=ET.Element(f"{{{NS}}}svg",width="1800",height="560",viewBox="0 0 1800 560")
    defs=element(root,"defs")
    marker=element(defs,"marker",id="arrowhead",markerWidth=10,markerHeight=10,refX=9,refY=5,
                   orient="auto",markerUnits="strokeWidth")
    element(marker,"path",d="M0,0 L10,5 L0,10 z",fill="#222")
    element(root,"rect",width=1800,height=560,fill="white")
    panel(root,22,"(a)")
    panel(root,648,"(b)",True)
    panel(root,1285,"(c)",True,True)
    for d in ["M530,305 H620","M1165,250 H1245","M1245,318 H1165"]:
        element(root,"path",d=d,fill="none",stroke="#222",stroke_width=6,marker_end="url(#arrowhead)")
    for x,y,text in [(575,390,"Cooling"),(655,147,"Strained"),(655,176,"substrate"),
                     (1205,144,"Ordering"),(1205,174,"transition"),(1205,393,"Thermal"),(1205,423,"reset")]:
        label(root,x,y,text)
    ET.indent(root)
    ET.ElementTree(root).write(OUT / "strain_dipole_ordering_three_panel.svg",encoding="utf-8",xml_declaration=True)
    print("Wrote outputs/strain_dipole_ordering_three_panel.svg")

if __name__=="__main__":
    main()
