"""
============================
Tutorial: Image construction
============================

How the photons of a laser scanning microscope become an image, written out in NumPy.
For your own data use :class:`tttrlib.CLSMImage`, which does the same in C++ for the
marker conventions of the common microscopes.
"""

#%%
import sys
from pathlib import Path
import tttrlib
import numpy as np
import pylab as p


def find_marker(channels, event_types, marker, event_type=1):
    """Positions of a marker in the event stream."""
    return np.flatnonzero((channels == marker) & (event_types == event_type))


#%%
# The scanner writes markers into the photon stream: one at the start of a frame, one at
# the start and one at the stop of every line. The laser moves at constant speed, so the
# time since the line start gives the pixel. A line lasts from its start to its stop;
# photons between a stop and the next start arrive while the laser moves back and are
# left out. The number of pixels in a line is free; here the image is square.
#
# ``make_image`` returns a histogram of micro times for every pixel of every frame.

def make_image(
        c, m, t, e,
        n_frames, n_lines, pixel_duration,
        channels,
        frame_marker=4,
        line_start=1,
        line_stop=2,
        n_pixel=None,
        tac_coarsening=32,
        n_tac_max=2**15):
    if n_pixel is None:
        n_pixel = n_lines  # assume squared image
    n_tac = int(n_tac_max // tac_coarsening)
    shape = (int(n_frames), int(n_lines), int(n_pixel), n_tac)

    # For every event: the line that started last, and the frame it is in.
    index = np.arange(len(c))
    starts = find_marker(c, e, line_start)
    stops = find_marker(c, e, line_stop)
    frames = find_marker(c, e, frame_marker)
    line = np.searchsorted(starts, index, side='right') - 1
    frame = np.searchsorted(frames, index, side='right') - 1
    # The number of the line within its frame.
    first_line = np.searchsorted(starts, frames, side='right')
    line_in_frame = line - first_line[np.maximum(frame, 0)]

    # Photons of the selected channels between a line start and its line stop.
    use = (e == 0) & np.isin(c, channels) & (line >= 0) & (frame >= 0) & (frame < n_frames)
    use &= np.searchsorted(stops, index, side='right') <= line
    use &= (line_in_frame >= 0) & (line_in_frame < n_lines)
    line, frame, line_in_frame = line[use], frame[use], line_in_frame[use]

    # The time since the line start gives the pixel, the micro time the histogram bin.
    since_start = t[use].astype(np.int64) - t[starts[line]].astype(np.int64)
    pixel = since_start // pixel_duration[line].astype(np.int64)
    tac = m[use] // tac_coarsening
    ok = (pixel < n_pixel) & (tac < n_tac)
    flat = np.ravel_multi_index(
        (frame[ok], line_in_frame[ok], pixel[ok], tac[ok]), shape)
    return np.bincount(flat, minlength=np.prod(shape)).reshape(shape)


# Make the `examples` package importable when this script is run directly,
# from any working directory.
sys.path[:0] = [str(_p) for _p in Path(__file__).resolve().parents
                if (_p / "examples" / "_example_data.py").is_file()][:1]


from examples._example_data import get_data_path

events = tttrlib.TTTR(str(get_data_path('imaging/pq/ht3/pq_ht3_clsm.ht3')), 1)

e = events.get_event_type()
c = events.get_routing_channel()
t = events.get_macro_times()
m = events.get_micro_times()

#%%
# In this file the frame marker is 4, the line start 1 and the line stop 2. They depend on
# the microscope. Counting them gives the size of the image: 41 frame markers and 256
# lines per frame. The last frame is often incomplete and is left out.

frame_marker_list = find_marker(c, e, 4)
line_start_marker_list = find_marker(c, e, 1)
line_stop_marker_list = find_marker(c, e, 2)
n_frames = len(frame_marker_list) - 1 # 41
n_line_start_marker = len(line_start_marker_list) # 10246
n_lines = n_line_start_marker // n_frames # 256
line_duration_valid = t[line_stop_marker_list] - t[line_start_marker_list]
n_pixel = 256
pixel_duration = line_duration_valid // n_pixel

image = make_image(
    c, m, t, e,
    n_frames,
    n_lines,
    pixel_duration,
    channels=np.array([0, 1]),
    tac_coarsening=256
)

#%%
# The sum over all micro times is the intensity image; the micro times of one pixel column
# show the fluorescence decay.

fig, ax = p.subplots(1, 2)
ax[0].imshow(image.sum(axis=(0, 3)), cmap='inferno')
ax[1].semilogy(image.sum(axis=(0, 1))[128])
p.show()
