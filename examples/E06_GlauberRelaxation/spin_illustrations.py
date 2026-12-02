"""Draw saved spin orientations and their complementary occupation encoding.

The projected ring depicts periodic connectivity. Arrow directions
share one fixed axis, independent of the site's position around the ring.
"""
from functools import lru_cache

import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Circle, FancyArrowPatch, Polygon, Rectangle
import numpy as np


UP = "#eeac62"
DOWN = "#222e49"
TEXT = "#202d41"
MUTED = "#546479"
SPECTATOR = "#147d73"
TIMES = (0, 1, 4, 16)
REVERSAL_TIMES = (7 / 16, 8 / 16)
CENTRE = 14


def saved_spins(times, spins, t):
    indices = np.flatnonzero(times == t)
    if len(indices) != 1 or spins.shape != (len(times), 64):
        raise ValueError(f"Expected one saved 64-spin observation at {t}")
    frame = spins[indices[0]]
    if not np.all(np.isin(frame, (-1, 1))):
        raise ValueError("Invalid signed spin")
    return frame


@lru_cache(maxsize=2)
def sphere_image(sign):
    """Orthographic sphere with a fixed diffuse light and a small specular highlight."""
    u = np.linspace(-1, 1, 144)
    x, y = np.meshgrid(u, u)
    r2 = x*x + y*y
    z = np.sqrt(np.maximum(0, 1-r2))
    diffuse = np.maximum(0, -.48*x + .62*y + .62*z)
    gloss = np.maximum(0, -.25*x + .34*y + .906*z)**20
    colour = np.array(to_rgb(UP if sign == 1 else DOWN))
    rgb = colour[None,None,:]*(.60 + .49*diffuse[:,:,None]) + .18*gloss[:,:,None]
    return np.dstack((np.clip(rgb,0,1),np.clip((1-np.sqrt(r2))*72,0,1)))


def moment(ax, x, y, radius, sign, zorder=3):
    """Put the arrow on the visible face of the site. Its tip projects past the pole."""
    ax.imshow(sphere_image(int(sign)), origin="lower", interpolation="bilinear",
              extent=(x-radius,x+radius,y-radius,y+radius), zorder=zorder)
    arrow = np.array([[-.125,-.66],[.125,-.66],[.125,.22],[.42,.22],
                      [0,1.22],[-.42,.22],[-.125,.22]])
    arrow[:,1] *= sign
    colour = "#432a19" if sign == 1 else "#f7faff"
    ax.add_patch(Polygon(arrow*radius+[x,y], closed=True,facecolor=colour,
                         edgecolor="#523c27" if sign==1 else "#536881",
                         linewidth=.26,joinstyle="round",zorder=zorder+1))


def ring_plate(times, spins):
    fig,ax=plt.subplots(figsize=(10.2,7.15))
    fig.subplots_adjust(left=.01,right=.99,top=.985,bottom=.02)
    ax.set(xlim=(-2.17,2.17),ylim=(-1.61,1.52),aspect="equal")
    ax.axis("off")
    angle=2*np.pi*np.arange(64)/64
    for j,t in enumerate(TIMES):
        frame=saved_spins(times,spins,t)
        cx=(-1.075,1.075)[j%2]
        cy=(.77,-.68)[j//2]
        # A shallow perspective puts site 0 at the back. All four panels share
        # the same projection, physical site radius and numbering.
        depth=1+.16*np.cos(angle)
        x=cx+.987*np.sin(angle)/depth
        y=cy+.65*np.cos(angle)/depth+.107
        closed_x=np.r_[x,x[0]]
        closed_y=np.r_[y,y[0]]
        ax.plot(closed_x,closed_y-.014,color="#dce0e3",lw=2.3,zorder=1)
        ax.plot(closed_x,closed_y,color="#9da8b2",lw=1.4,zorder=2)
        for site in np.argsort(-y):
            moment(ax,x[site],y[site],.035/depth[site],int(frame[site]))
        ax.text(cx,cy,rf"$\alpha t = {t}$",ha="center",va="center",fontsize=17,color=TEXT)
    for x,sign,label in [(-.73,1,"Up  (+1)"),(.14,-1,"Down  (−1)")]:
        moment(ax,x,-1.51,.052,sign)
        ax.text(x+.095,-1.51,label,ha="left",va="center",color=TEXT,fontsize=11)
    return fig


def flip_pair(times, spins):
    before,after=(saved_spins(times,spins,t) for t in REVERSAL_TIMES)
    if list(np.flatnonzero(before!=after)) != [CENTRE]:
        raise ValueError("The recorded local reversal differs from the reference frames")
    site_ids=np.array([CENTRE-1,CENTRE,CENTRE+1])
    return before[site_ids],after[site_ids]


def physical_reversal(before, after):
    fig,ax=plt.subplots(figsize=(8.8,2.15))
    fig.subplots_adjust(left=.015,right=.985,top=.97,bottom=.025)
    ax.set(xlim=(-.5,6.6),ylim=(-.53,1.08),aspect="equal")
    ax.axis("off")
    for start,state,time in [(0,before,REVERSAL_TIMES[0]),(4.1,after,REVERSAL_TIMES[1])]:
        ax.plot([start-.36,start+2.36],[.10,.10],lw=2,color="#adb6be",zorder=1)
        for i,s in enumerate(state):
            moment(ax,start+i,.1,.255,int(s))
            ax.text(start+i,-.37,str(CENTRE+i-1),ha="center",fontsize=9,color=MUTED)
        ax.text(start+1,.78,rf"$\alpha t = {time:g}$",ha="center",color=TEXT,fontsize=13)
    ax.add_patch(FancyArrowPatch((2.72,.1),(3.36,.1),arrowstyle="-|>",mutation_scale=15,
                                 color=MUTED,lw=1.3))
    return fig


def encoded_reversal(before, after):
    fig,ax=plt.subplots(figsize=(8.8,3.2))
    fig.subplots_adjust(left=.015,right=.985,top=.98,bottom=.02)
    ax.set(xlim=(-.57,6.5),ylim=(-1.02,1.42),aspect="equal")
    ax.axis("off")
    for side,(start,spins,title) in enumerate([(0,before,"Before"),(4.05,after,"After")]):
        ax.text(start+.9,1.18,title,ha="center",fontsize=14,color=TEXT)
        for i,spin in enumerate(spins):
            x=start+.9*i
            ax.plot([x,x],[.49,-.13],lw=1.1,color="#aab4bb",zorder=1)
            for y,label in zip((.49,-.13), ("A","B") if spin==1 else ("B","A")):
                ax.add_patch(Circle((x,y),.195,fc="#e6eaed" if label=="A" else "#566578",
                                    ec="#75828e",lw=.8,zorder=2))
                ax.text(x,y,label,ha="center",va="center",fontsize=12,weight="bold",
                        color=TEXT if label=="A" else "white",zorder=3)
            if side==0 and i in (0,2):
                ax.add_patch(Circle((x,.49),.231,fill=False,ec=SPECTATOR,lw=1.8,zorder=4))
            ax.add_patch(Rectangle((x-.095,-.68),.19,.19,fc="#c2c9cc",ec="#89959a",lw=.7))
        if side==0:
            ax.add_patch(FancyArrowPatch((start+1.23,.48),(start+1.23,-.14),arrowstyle="<->",
                                         mutation_scale=10,color=TEXT,lw=1.25))
    ax.add_patch(FancyArrowPatch((2.49,.18),(3.33,.18),arrowstyle="-|>",mutation_scale=15,color=MUTED,lw=1.3))
    ax.add_patch(Circle((1.02,-.91),.067,fill=False,ec=SPECTATOR,lw=1.6))
    ax.text(1.17,-.91,"Spectator read",va="center",color=TEXT,fontsize=9)
    ax.add_patch(Rectangle((3.42,-.977),.134,.134,fc="#c2c9cc",ec="#89959a",lw=.7))
    ax.text(3.69,-.91,"Fixed padding",va="center",color=TEXT,fontsize=9)
    return fig
