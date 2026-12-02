#
# LSST Data Management System
# Copyright 2026 LSST Corporation.
#
# This product includes software developed by the
# LSST Project (http://www.lsst.org/).
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the LSST License Statement and
# the GNU General Public License along with this program.  If not,
# see <http://www.lsstcorp.org/LegalNotices/>.
#

"""Draw sky coordinate axes on a matplotlib Axes using AST.

The axes are drawn by `starlink.Ast.Plot` using the matplotlib grf
plugin, so arbitrary AST WCS transforms are supported with no FITS
approximation.
"""

__all__ = ["astFrameSetFromWcs", "WcsAxesManager"]

import logging

import astshim
import matplotlib.artist
import matplotlib.lines
import matplotlib.text
import matplotlib.transforms
import starlink.Ast
from matplotlib.backends.backend_agg import RendererAgg
from starlink.Grf import grf_matplotlib

_LOG = logging.getLogger(__name__)


class _AstStringSource:
    """Present AST native serialization text to `starlink.Ast.Channel`.

    `starlink.Ast.Channel` reads via an object with an ``astsource``
    method returning one line per call, and `None` at end of input.

    Parameters
    ----------
    text : `str`
        AST native serialization of an AST object.
    """

    def __init__(self, text):
        self._lines = text.splitlines()
        self._pos = 0

    def astsource(self):
        if self._pos >= len(self._lines):
            return None
        line = self._lines[self._pos]
        self._pos += 1
        return line


def astFrameSetFromWcs(wcs):
    """Convert an afw SkyWcs to a starlink-pyast FrameSet.

    Parameters
    ----------
    wcs : `lsst.afw.geom.SkyWcs`
        The WCS to convert.

    Returns
    -------
    frameSet : `starlink.Ast.FrameSet`
        FrameSet whose base frame is LSST 0-based pixel coordinates
        (domain ``PIXELS``) and whose current frame is sky coordinates
        in radians (domain ``SKY``).

    Notes
    -----
    The conversion serializes the WCS's underlying `astshim.FrameDict`
    to AST native text and reads it back with pyast, so the result is
    exact; no FITS approximation is involved.
    """
    stream = astshim.StringStream()
    astshim.Channel(stream).write(wcs.getFrameDict())
    channel = starlink.Ast.Channel(_AstStringSource(stream.getSinkData()))
    return channel.read()


class _MeasuringGrf(grf_matplotlib):
    """The matplotlib grf, measuring text with a renderer of its own.

    The AST axes are built while the canvas is being drawn, and some
    versions of `starlink.Grf.grf_matplotlib` measure a string by drawing
    it, so measuring with the canvas renderer would paint the measured
    strings into the image being drawn.

    Parameters
    ----------
    axes : `matplotlib.axes.Axes`
        The axes to draw on.
    renderer : `matplotlib.backend_bases.RendererBase`
        Renderer used only to measure text.
    """

    def __init__(self, axes, renderer):
        self._measuringRenderer = renderer
        super().__init__(axes)

    def find_renderer(self, fig):
        return self._measuringRenderer


class _AstAxesArtist(matplotlib.artist.Artist):
    """Draw the AST axes of a `WcsAxesManager`.

    The AST artists are rebuilt when this artist is drawn if the view or
    the axes geometry differs from what they were built for, so the draw
    that shows a new view also shows axes laid out for it.  The AST
    artists are held by this artist rather than by the axes because the
    axes collect the children they will draw before drawing any of them.

    Parameters
    ----------
    manager : `WcsAxesManager`
        The manager whose AST artists are drawn.
    """

    def __init__(self, manager):
        super().__init__()
        self._manager = manager
        self.set_zorder(matplotlib.lines.Line2D.zorder)
        # The AST artists carry their own clipping: the lines are clipped
        # to the axes, but the labels outside the axes must not be.
        self.set_clip_on(False)

    @matplotlib.artist.allow_rasterization
    def draw(self, renderer):
        if not self.get_visible():
            return
        self._manager._rebuildIfChanged()
        for artist in sorted(self._manager.artists, key=lambda a: a.get_zorder()):
            artist.draw(renderer)
        self.stale = False

    def get_window_extent(self, renderer=None):
        return self._union([a.get_window_extent(renderer) for a in self._manager.artists])

    def get_tightbbox(self, renderer=None):
        return self._union([a.get_tightbbox(renderer) for a in self._manager.artists])

    @staticmethod
    def _union(boxes):
        boxes = [box for box in boxes if box is not None]
        if not boxes:
            return matplotlib.transforms.Bbox.null()
        return matplotlib.transforms.Bbox.union(boxes)


class WcsAxesManager:
    """Manage AST-drawn sky coordinate axes on a matplotlib Axes.

    All visible axis furniture (border, ticks, labels, optional grid)
    is drawn by AST; matplotlib's own axis furniture is hidden while
    this manager is active and restored by `remove`.

    The axes' data coordinates must be pixel coordinates in the LSST
    convention, matching the base frame of ``frameSet`` as produced by
    `astFrameSetFromWcs`: the center of the first pixel of the parent
    image is at (0, 0), and a subimage keeps its parent's coordinates
    (its pixel coordinates start at the subimage's XY0, not at zero).
    This differs from the FITS convention, in which the first pixel of
    the image is centered at (1, 1).

    Parameters
    ----------
    axes : `matplotlib.axes.Axes`
        The axes to draw on.
    frameSet : `starlink.Ast.FrameSet`
        Pixel-to-sky transform, base frame in axes data coordinates.
    grid : `bool`, optional
        Draw the full curvilinear coordinate grid across the image?
    useSexagesimal : `bool`, optional
        Format labels as e.g. HH:MM:SS.s rather than decimal degrees.
    extraOptions : `str`, optional
        Comma-separated AST Plot attribute settings appended after the
        defaults, so they take precedence (e.g.
        ``"Colour(grid)=2, Width(border)=2"``).

    Notes
    -----
    The AST axes are built when the manager is created, and rebuilt
    whenever the canvas is drawn with view limits, an axes size or a
    figure dpi that differ from those they were last built for.  A zoom,
    pan or resize therefore costs a single canvas draw, which shows the
    new view with axes laid out for it.  A failure to rebuild during a
    draw is logged and leaves the view without AST axes until it next
    changes.

    While a mouse button is held, as when dragging to pan, the rebuild is
    deferred so that each frame of the drag costs only a render; the
    existing axes move with the view until the button is released, which
    requests the draw that rebuilds them.

    AST colour values are 1-based indices into the grf colour table
    (see `starlink.Grf.grf_matplotlib`), not colour names:
    1=default, 2=red, 3=green, 4=blue, 5=cyan, 6=magenta, 7=yellow,
    8=black, 9=dark grey, 10=grey, 11=light grey, 12=white.
    """

    def __init__(self, axes, frameSet, *,
                 grid=False, useSexagesimal=False, extraOptions=""):
        self._axes = axes
        self._frameSet = frameSet
        self._grid = grid
        self._useSexagesimal = useSexagesimal
        self._extraOptions = extraOptions
        self.artists = []
        self._builtFor = None

        self._savedVisibility = (
            axes.xaxis.get_visible(),
            axes.yaxis.get_visible(),
            {name: spine.get_visible() for name, spine in axes.spines.items()},
        )
        axes.xaxis.set_visible(False)
        axes.yaxis.set_visible(False)
        for spine in axes.spines.values():
            spine.set_visible(False)

        self._astArtist = _AstAxesArtist(self)
        axes.add_artist(self._astArtist)

        self._buttonHeld = False
        canvas = axes.get_figure().canvas
        self._callbackIds = [
            canvas.mpl_connect("button_press_event", self._onButtonPress),
            canvas.mpl_connect("button_release_event", self._onButtonRelease),
            canvas.mpl_connect("figure_leave_event", self._onButtonRelease),
        ]

        try:
            self.draw()
        except Exception:
            # Restore the matplotlib furniture so the axes remain
            # usable as ordinary pixel axes.
            self.remove()
            raise

    def _plotOptions(self):
        """Return the AST Plot options string for the current state."""
        options = ["DrawTitle=0"]
        options.append("Grid=1" if self._grid else "Grid=0")
        if not self._useSexagesimal:
            # Decimal degrees; ".*" lets the Plot choose the precision
            # needed to keep adjacent labels distinct.
            options.append("Format(1)=d.*")
            options.append("Format(2)=d.*")
        if self._extraOptions:
            options.append(self._extraOptions)
        return ", ".join(options)

    def draw(self):
        """Build the AST axes for the current view now.

        The axes are otherwise rebuilt as needed when the canvas is drawn;
        building them here raises any AST failure to the caller.
        """
        self._build()
        self._astArtist.stale = True

    def _viewState(self):
        """Return the state that the layout of the AST axes depends on:
        the view limits, the axes size in pixels and the figure dpi.
        """
        bbox = self._axes.bbox
        return (self._axes.get_xlim(), self._axes.get_ylim(),
                bbox.width, bbox.height, self._axes.get_figure().dpi)

    def _needsRebuild(self):
        """Return whether the AST axes should be rebuilt: the view has
        changed since they were last built and no mouse button is held.
        """
        return not self._buttonHeld and self._viewState() != self._builtFor

    def _rebuildIfChanged(self):
        """Rebuild the AST axes if needed; called while the canvas is
        being drawn.

        A failure is logged rather than raised so that the rest of the
        figure is still drawn.
        """
        if self._needsRebuild():
            try:
                self._build()
            except Exception as e:
                _LOG.warning("Unable to draw WCS axes for the current view (%s)", e)

    def _onButtonPress(self, event):
        """Defer rebuilds while the button is held; matplotlib callback."""
        self._buttonHeld = True

    def _onButtonRelease(self, event):
        """End the deferral of rebuilds; matplotlib callback.

        Also called when the pointer leaves the figure, since a button
        released outside the figure sends no release event.  The draw
        requested here is combined by interactive backends with the one
        the navigation toolbar requests when a drag ends.
        """
        self._buttonHeld = False
        if self._needsRebuild():
            self._axes.get_figure().canvas.draw_idle()

    def _build(self):
        """Build the AST artists for the current view and axes geometry.

        The grf adds what it draws to the axes, so the new artists are
        detached from the axes and held by this manager instead, to be
        drawn by its `_AstAxesArtist`.  The axes are not marked stale by
        any of this: nothing they draw changes, and a figure marked stale
        while it is being drawn can make an interactive backend draw it
        again.
        """
        ax = self._axes
        fig = ax.get_figure()
        self.artists = []
        # Recorded first so that a failure is not retried until the view
        # changes again.
        self._builtFor = self._viewState()

        xlo, xhi = ax.get_xlim()
        ylo, yhi = ax.get_ylim()
        box = (xlo, ylo, xhi, yhi)
        renderer = RendererAgg(fig.bbox.width, fig.bbox.height, fig.dpi)

        before = set(ax.lines) | set(ax.texts)
        staleCallback = ax.stale_callback
        ax.stale_callback = None
        try:
            plot = starlink.Ast.Plot(self._frameSet, box, box,
                                     _MeasuringGrf(ax, renderer),
                                     self._plotOptions())
            plot.grid()
        finally:
            # grid() may have drawn some artists before failing.
            built = [a for a in list(ax.lines) + list(ax.texts) if a not in before]
            for artist in built:
                artist.remove()
            ax.stale_callback = staleCallback

        for artist in built:
            artist.set_figure(fig)
            # The axes clipped every artist to the axes patch, but the
            # exterior labels sit just outside it.
            if isinstance(artist, matplotlib.text.Text):
                artist.set_clip_on(False)
        self.artists = built

    def setSexagesimal(self, useSexagesimal):
        """Switch between sexagesimal and decimal degree labels.

        Parameters
        ----------
        useSexagesimal : `bool`
            Format labels as e.g. HH:MM:SS.s iff True.
        """
        useSexagesimal = bool(useSexagesimal)
        if useSexagesimal != self._useSexagesimal:
            self._useSexagesimal = useSexagesimal
            self.draw()

    def remove(self):
        """Remove the AST axes and restore matplotlib's axis furniture."""
        canvas = self._axes.get_figure().canvas
        for callbackId in self._callbackIds:
            canvas.mpl_disconnect(callbackId)
        self._callbackIds = []
        self._buttonHeld = False

        try:
            self._astArtist.remove()
        except (ValueError, NotImplementedError):
            # Already gone, e.g. the axes were cleared.
            pass
        self.artists = []

        xVisible, yVisible, spines = self._savedVisibility
        self._axes.xaxis.set_visible(xVisible)
        self._axes.yaxis.set_visible(yVisible)
        for name, visible in spines.items():
            self._axes.spines[name].set_visible(visible)
