"""Render the two measured energy slices saved in the slice directory.

Usage: python3 render_slices.py /path/to/burst_slices output.mp4
"""
from pathlib import Path
import struct
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, PowerNorm, Normalize
import numpy as np
from scipy.ndimage import map_coordinates

source = Path(sys.argv[1])
destination = Path(sys.argv[2])
slices = []
sample_times = []
for path in sorted(source.glob("sl_t*.bin")):
    with path.open("rb") as handle:
        n, side, t = struct.unpack("<idd", handle.read(20))
        slices.append(np.fromfile(handle, dtype="<f4", count=2*n*n).reshape(2, n, n))
        sample_times.append(t)
slices = np.asarray(slices)
sample_times = np.asarray(sample_times)
centers = np.arange(1978, 2009)
averages = []
for t in centers:
    selection = np.abs(sample_times - t) <= 5
    assert selection.sum() == 11
    averages.append(slices[selection].mean(axis=0, dtype=np.float64))
averages = np.asarray(averages)

# At each radius, sample the same equatorial image at 720 uniformly spaced angles.
# Subtract this mean at each pixel so the nonspherical part is visible.
rad = np.arange(0, 17., 0.05)
angle = np.arange(720) * (2*np.pi / 720)
dx = side / n
q = (np.arange(n) + 0.5) * dx - side/2
X, Y = np.meshgrid(q, q)
R = np.hypot(X,Y)
sample_points = [n/2-0.5 + rad[:,None]*func(angle)[None,:]/dx for func in (np.sin, np.cos)]
residual = []
for top, _ in averages:
    circular = map_coordinates(top, sample_points, order=1, mode="nearest").mean(axis=1)
    residual.append(top - np.interp(R, rad, circular))
residual = np.asarray(residual)
region = np.abs(q) <= 11.5
window = (slice(np.flatnonzero(region)[0], np.flatnonzero(region)[-1]+1),)*2
q = q[region]
top = averages[:,0,window[0],window[1]]
side_view = averages[:,1,window[0],window[1]]
extra = residual[:,window[0],window[1]]
extent = (q[0]-dx/2, q[-1]+dx/2) * 2
emax = float(max(top.max(), side_view.max()))
excess_max = np.quantile(abs(extra),0.999)
ink, paper, dim = "#10141e", "#fff5dd", "#b6c0cc"
heat = LinearSegmentedColormap.from_list("density", ["#11121f","#321b4b","#79305d","#bf5257","#ed884e","#ffc963","#fff5bc"])
signed = LinearSegmentedColormap.from_list("excess", ["#7ddcf0","#337dad","#182a41","#11151e","#46331c","#cf9040","#ffda7d"])
fig = plt.figure(figsize=(12.8,6.8), dpi=100, facecolor=ink)
font = "DejaVu Sans"
def write(x, y, words, **options):
    return fig.text(x,y,words, fontfamily=font, color=options.pop("color",paper), **options)
write(.045,.907,"A spinning oval made of waves", fontsize=30, fontweight="bold")
write(.046,.842,"Two slices through the same 3D wave. Each frame averages one fast pulse.",fontsize=14,color=dim)
locations = [.045, .367, .689]
images, axes = [], []
for k, (left, label, data) in enumerate(zip(locations, ["From above","From the side","The part that sticks out"], [top,side_view,extra])):
    write(left, .752, label, fontsize=16, fontweight="bold")
    ax = fig.add_axes([left,.206,.265,.499], facecolor=ink)
    ax.set_xticks([]); ax.set_yticks([])
    for edge in ax.spines.values(): edge.set_color("#414452")
    norm = PowerNorm(.70,0,emax,clip=True) if k<2 else Normalize(-excess_max,excess_max,clip=True)
    image = ax.imshow(data[0], origin="lower", extent=extent, interpolation="bilinear", norm=norm,
                      cmap=heat if k<2 else signed)
    axes.append(ax); images.append(image)
write(.046,.136,"Brighter = more energy. Both slices use the same scale.",fontsize=13,color=dim)
write(.689,.136,"Gold = extra     Blue = missing",fontsize=13,color="#f4d69b")
write(.689,.096,"compared with the circular average.",fontsize=12,color=dim)
clock = write(.046,.069,"",fontsize=12,color="#dee6eb")
ff = subprocess.Popen(["ffmpeg","-nostdin","-hide_banner","-loglevel","error","-n","-f","rawvideo",
                       "-pixel_format","rgba","-video_size","1280x680","-framerate","5","-i","pipe:0",
                       "-vf","fps=30","-c:v","libx264","-crf","18","-pix_fmt","yuv420p",
                       "-movflags","+faststart",str(destination)], stdin=subprocess.PIPE)
contours = []
for i,t in enumerate(centers):
    for artist in contours: artist.remove()
    contours.clear()
    for k, data in enumerate((top, side_view, extra)):
        images[k].set_data(data[i])
        if k<2:
            contours.append(axes[k].contour(q,q,data[i], levels=[.12*emax,.48*emax],
                                            colors=["#fbdccb"], alpha=.62,linewidths=.8))
    clock.set_text(f"Simulation time  {t:,}")
    fig.canvas.draw()
    for j in range(3 if i in (0,len(centers)-1) else 1):
        ff.stdin.write(fig.canvas.buffer_rgba())
ff.stdin.close()
if ff.wait():
    raise RuntimeError("ffmpeg could not encode the slice movie")
print(destination)
