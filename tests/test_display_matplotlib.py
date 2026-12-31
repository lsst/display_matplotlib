#
# Copyright 2008-2017  AURA/LSST.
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
# see <https://www.lsstcorp.org/LegalNotices/>.
#
"""
Tests for display_matplotlib
"""
import unittest

import matplotlib
import numpy as np
matplotlib.use("Agg")
import matplotlib.figure  # noqa: E402
import matplotlib.text  # noqa: E402
from matplotlib.backends.backend_agg import FigureCanvasAgg  # noqa: E402

import lsst.utils.tests  # noqa: E402
import lsst.geom  # noqa: E402
import lsst.afw.display as afwDisplay  # noqa: E402
import lsst.afw.geom as afwGeom  # noqa: E402
import lsst.afw.image as afwImage  # noqa: E402


def makeTestWcs():
    """Return a rotated TAN SkyWcs for testing."""
    return afwGeom.makeSkyWcs(
        crpix=lsst.geom.Point2D(100, 75),
        crval=lsst.geom.SpherePoint(30.0, -45.0, lsst.geom.degrees),
        cdMatrix=afwGeom.makeCdMatrix(scale=3.0*lsst.geom.arcseconds,
                                      orientation=30*lsst.geom.degrees),
    )


def makeFineTestWcs():
    """Return a fine-scale TAN SkyWcs whose decimal labels are wide.

    At this scale the numeric labels nearly fill the gap between ticks,
    so any mismatch between the axes geometry AST measures against and
    the geometry it is finally drawn at makes them overlap.
    """
    return afwGeom.makeSkyWcs(
        crpix=lsst.geom.Point2D(150, 150),
        crval=lsst.geom.SpherePoint(53.0876, -27.5207, lsst.geom.degrees),
        cdMatrix=afwGeom.makeCdMatrix(scale=0.2*lsst.geom.arcseconds,
                                      orientation=0*lsst.geom.degrees),
    )


class AstFrameSetTestCase(lsst.utils.tests.TestCase):
    """Tests for the SkyWcs to pyast FrameSet conversion."""

    def testRoundTrip(self):
        """The pyast FrameSet must reproduce pixelToSky.

        afw transforms through astshim, which links the C AST library,
        while starlink-pyast bundles its own copy of AST.  When both are
        the same AST build the results agree exactly, but the two
        packages are versioned and released independently and can go
        out of sync. Compare with a tolerance (1e-13 rad, ~2e-8 arcsec)
        that absorbs that drift but is far below any real conversion error.
        """
        from lsst.display.matplotlib.wcsAxes import astFrameSetFromWcs

        wcs = makeTestWcs()
        frameSet = astFrameSetFromWcs(wcs)
        for x, y in [(0.0, 0.0), (100.0, 75.0), (199.5, 149.5), (-20.0, 300.0)]:
            sky = wcs.pixelToSky(x, y)
            result = frameSet.tran([[x], [y]])
            self.assertFloatsAlmostEqual(result[0][0], sky[0].asRadians(), rtol=0, atol=1e-13)
            self.assertFloatsAlmostEqual(result[1][0], sky[1].asRadians(), rtol=0, atol=1e-13)


def makeWcsAxes(**kwargs):
    """Create an Agg figure with pixel-coordinate axes and a manager.

    Returns the (axes, manager) pair.
    """
    from lsst.display.matplotlib.wcsAxes import WcsAxesManager, astFrameSetFromWcs

    fig = matplotlib.figure.Figure(figsize=(8, 6))
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(111)
    ax.set_xlim(-0.5, 199.5)
    ax.set_ylim(-0.5, 149.5)
    wcs = makeTestWcs()
    manager = WcsAxesManager(ax, astFrameSetFromWcs(wcs), **kwargs)
    return ax, manager


def sendMouseEvent(canvas, name, button=1):
    """Deliver a mouse button event at the middle of the canvas."""
    from matplotlib.backend_bases import MouseEvent

    width, height = canvas.get_width_height()
    MouseEvent(name, canvas, width/2, height/2, button=button)._process()


class WcsAxesManagerTestCase(lsst.utils.tests.TestCase):
    """Tests for WcsAxesManager drawing and artist lifecycle."""

    def testDrawCreatesArtists(self):
        ax, manager = makeWcsAxes()
        self.assertGreater(len(manager.artists), 0)
        # The AST artists are drawn by a single artist on the axes rather
        # than held by the axes themselves, so the axes cannot have
        # collected a stale set of them when a draw rebuilds them.
        self.assertEqual(len(ax.artists), 1)
        axesArtists = set(ax.lines) | set(ax.texts)
        for artist in manager.artists:
            self.assertNotIn(artist, axesArtists)
        # Sky axis labels come from the AST SkyFrame.
        texts = [a.get_text() for a in manager.artists
                 if isinstance(a, matplotlib.text.Text)]
        self.assertIn("Right ascension", texts)
        self.assertIn("Declination", texts)

    def testFurnitureHidden(self):
        ax, manager = makeWcsAxes()
        self.assertFalse(ax.xaxis.get_visible())
        self.assertFalse(ax.yaxis.get_visible())
        for spine in ax.spines.values():
            self.assertFalse(spine.get_visible())

    def testTextNotClipped(self):
        ax, manager = makeWcsAxes()
        for artist in manager.artists:
            if isinstance(artist, matplotlib.text.Text):
                self.assertFalse(artist.get_clip_on())

    def testDecimalLabelsByDefault(self):
        ax, manager = makeWcsAxes()
        tickLabels = [a.get_text() for a in manager.artists
                      if isinstance(a, matplotlib.text.Text) and
                      a.get_text() not in ("Right ascension", "Declination")]
        self.assertGreater(len(tickLabels), 0)
        for label in tickLabels:
            self.assertNotIn(":", label)
        # AST chooses the precision; the labels must be decimal degrees
        # and adjacent labels must be distinct.
        self.assertTrue(any("." in label for label in tickLabels))
        self.assertEqual(len(tickLabels), len(set(tickLabels)))

    def testSexagesimalLabels(self):
        ax, manager = makeWcsAxes(useSexagesimal=True)
        tickLabels = [a.get_text() for a in manager.artists
                      if isinstance(a, matplotlib.text.Text)]
        self.assertTrue(any(":" in label for label in tickLabels))

    def testRebuildOnDrawAfterLimitChange(self):
        """A view change rebuilds the axes in the next canvas draw."""
        ax, manager = makeWcsAxes()
        oldArtists = list(manager.artists)
        ax.set_xlim(50, 150)
        ax.set_ylim(40, 110)
        # Nothing is rebuilt until the new view is drawn.
        self.assertEqual(manager.artists, oldArtists)
        ax.get_figure().canvas.draw()
        self.assertGreater(len(manager.artists), 0)
        self.assertNotEqual(manager.artists, oldArtists)

    def testRebuildOnDrawAfterResize(self):
        """Resizing the figure re-spaces the labels for the new geometry."""
        ax, manager = makeWcsAxes()
        oldArtists = list(manager.artists)
        fig = ax.get_figure()
        fig.set_size_inches(3, 3)
        fig.canvas.draw()
        self.assertGreater(len(manager.artists), 0)
        self.assertNotEqual(manager.artists, oldArtists)

    def testNoRebuildWhenViewUnchanged(self):
        """Drawing at the view and size already built for keeps the axes.

        Interactive web backends (e.g. ipympl) repaint repeatedly at the
        size the figure already has, so a draw must only rebuild the axes
        when the view limits or the axes geometry have changed.
        """
        ax, manager = makeWcsAxes()
        oldArtists = list(manager.artists)
        canvas = ax.get_figure().canvas
        canvas.draw()
        canvas.draw()
        self.assertEqual(manager.artists, oldArtists)

    def testViewChangeRequestsNoFurtherDraw(self):
        """A view change is shown by a single canvas draw.

        The axes are rebuilt inside the draw that shows the new view, so
        nothing may schedule a second draw to show the rebuilt axes.
        """
        from matplotlib.backend_bases import TimerBase

        ax, manager = makeWcsAxes()
        canvas = ax.get_figure().canvas
        timers = []
        drawRequests = []

        def newTimer(*args, **kwargs):
            timers.append(None)
            return TimerBase(*args, **kwargs)

        canvas.new_timer = newTimer
        canvas.draw_idle = lambda *args, **kwargs: drawRequests.append(None)
        oldArtists = list(manager.artists)
        ax.set_xlim(50, 150)
        ax.set_ylim(40, 110)
        canvas.draw()
        self.assertNotEqual(manager.artists, oldArtists)
        self.assertEqual(timers, [])
        self.assertEqual(drawRequests, [])

    def testRebuildDuringDrawLeavesFigureClean(self):
        """Rebuilding inside a draw must not mark the figure stale.

        Interactive backends redraw a stale figure, so the artists made
        and detached while rebuilding must not report a change to it.
        """
        ax, manager = makeWcsAxes()
        fig = ax.get_figure()
        fig.canvas.draw()
        staleMarks = []
        fig.stale_callback = lambda artist, val: staleMarks.append(val)
        fig.canvas.draw()
        nBaseline = len(staleMarks)

        ax.set_xlim(50, 150)
        staleMarks.clear()
        oldArtists = list(manager.artists)
        fig.canvas.draw()
        self.assertNotEqual(manager.artists, oldArtists)
        self.assertEqual(len(staleMarks), nBaseline)

    def testRebuiltArtistsAreRendered(self):
        """The artists rebuilt during a draw are the ones it renders."""
        ax, manager = makeWcsAxes()
        canvas = ax.get_figure().canvas
        # The Agg canvas re-uses its renderer while the figure size and
        # dpi are unchanged, so this records the strings the draw renders.
        renderer = canvas.get_renderer()
        drawText = renderer.draw_text
        rendered = []

        def recordText(gc, x, y, s, *args, **kwargs):
            rendered.append(s)
            return drawText(gc, x, y, s, *args, **kwargs)

        renderer.draw_text = recordText
        ax.set_xlim(50, 150)
        ax.set_ylim(40, 110)
        canvas.draw()
        expected = [a.get_text() for a in manager.artists
                    if isinstance(a, matplotlib.text.Text) and a.get_text()]
        self.assertGreater(len(expected), 0)
        self.assertEqual(sorted(rendered), sorted(expected))

    def testTightBboxIncludesLabels(self):
        """The exterior labels count towards the figure's tight bbox."""
        ax, manager = makeWcsAxes()
        fig = ax.get_figure()
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        # Pad by a pixel for the rounding of the inch to pixel conversion.
        tight = fig.get_tightbbox(renderer).transformed(fig.dpi_scale_trans).padded(1.0)
        for artist in manager.artists:
            if isinstance(artist, matplotlib.text.Text) and artist.get_text():
                box = artist.get_window_extent(renderer)
                self.assertTrue(tight.contains(box.x0, box.y0), artist.get_text())
                self.assertTrue(tight.contains(box.x1, box.y1), artist.get_text())

    def testRebuildFailureDuringDraw(self):
        """An AST failure while drawing drops the axes, not the draw.

        The failure is reported once for the view it happened at, not
        again on every repaint of that view.
        """
        ax, manager = makeWcsAxes()
        manager._extraOptions = "NoSuchAttr=1"
        ax.set_xlim(50, 150)
        canvas = ax.get_figure().canvas
        with self.assertLogs("lsst.display.matplotlib.wcsAxes", level="WARNING"):
            canvas.draw()
        self.assertEqual(manager.artists, [])
        with self.assertNoLogs("lsst.display.matplotlib.wcsAxes", level="WARNING"):
            canvas.draw()

    def testNoRebuildWhileButtonHeld(self):
        """Draws made while a mouse button is held, as when dragging to
        pan, move the existing axes with the view instead of rebuilding
        them; releasing the button requests the draw that rebuilds them.
        """
        ax, manager = makeWcsAxes()
        canvas = ax.get_figure().canvas
        drawRequests = []
        canvas.draw_idle = lambda *args, **kwargs: drawRequests.append(None)
        oldArtists = list(manager.artists)

        sendMouseEvent(canvas, "button_press_event")
        for shift in (10, 20, 30):
            ax.set_xlim(-0.5 + shift, 199.5 + shift)
            canvas.draw()
        self.assertEqual(manager.artists, oldArtists)
        self.assertEqual(drawRequests, [])

        sendMouseEvent(canvas, "button_release_event")
        self.assertEqual(len(drawRequests), 1)
        canvas.draw()
        self.assertNotEqual(manager.artists, oldArtists)

    def testClickRequestsNoDraw(self):
        """A press and release that leave the view alone request no draw."""
        ax, manager = makeWcsAxes()
        canvas = ax.get_figure().canvas
        drawRequests = []
        canvas.draw_idle = lambda *args, **kwargs: drawRequests.append(None)
        sendMouseEvent(canvas, "button_press_event")
        sendMouseEvent(canvas, "button_release_event")
        self.assertEqual(drawRequests, [])

    def testLeavingFigureEndsDeferral(self):
        """Leaving the figure ends the deferral of rebuilds, since a button
        released outside the figure sends no release event.
        """
        from matplotlib.backend_bases import LocationEvent

        ax, manager = makeWcsAxes()
        canvas = ax.get_figure().canvas
        drawRequests = []
        canvas.draw_idle = lambda *args, **kwargs: drawRequests.append(None)
        oldArtists = list(manager.artists)
        sendMouseEvent(canvas, "button_press_event")
        ax.set_xlim(50, 150)
        LocationEvent("figure_leave_event", canvas, 0, 0)._process()
        self.assertEqual(len(drawRequests), 1)
        canvas.draw()
        self.assertNotEqual(manager.artists, oldArtists)

    def testNoRedrawAfterRemove(self):
        ax, manager = makeWcsAxes()
        canvas = ax.get_figure().canvas
        manager.remove()
        drawRequests = []
        canvas.draw_idle = lambda *args, **kwargs: drawRequests.append(None)
        sendMouseEvent(canvas, "button_press_event")
        ax.set_xlim(50, 150)
        sendMouseEvent(canvas, "button_release_event")
        self.assertEqual(drawRequests, [])
        canvas.draw()
        self.assertEqual(manager.artists, [])
        self.assertEqual(len(ax.artists), 0)
        self.assertEqual(len(ax.lines), 0)

    def testSetSexagesimal(self):
        ax, manager = makeWcsAxes()

        def tickLabels():
            return [a.get_text() for a in manager.artists
                    if isinstance(a, matplotlib.text.Text)]

        self.assertFalse(any(":" in label for label in tickLabels()))
        manager.setSexagesimal(True)
        self.assertTrue(any(":" in label for label in tickLabels()))
        manager.setSexagesimal(False)
        self.assertFalse(any(":" in label for label in tickLabels()))

    def testConstructorFailureRestoresFurniture(self):
        from lsst.display.matplotlib.wcsAxes import WcsAxesManager, astFrameSetFromWcs

        fig = matplotlib.figure.Figure(figsize=(8, 6))
        FigureCanvasAgg(fig)
        ax = fig.add_subplot(111)
        ax.set_xlim(-0.5, 199.5)
        ax.set_ylim(-0.5, 149.5)
        with self.assertRaises(Exception):
            WcsAxesManager(ax, astFrameSetFromWcs(makeTestWcs()),
                           extraOptions="NoSuchAttr=1")
        self.assertTrue(ax.xaxis.get_visible())
        self.assertTrue(ax.yaxis.get_visible())
        for spine in ax.spines.values():
            self.assertTrue(spine.get_visible())
        self.assertEqual(len(ax.lines) + len(ax.texts) + len(ax.artists), 0)

    def testRemove(self):
        ax, manager = makeWcsAxes()
        manager.remove()
        self.assertEqual(manager.artists, [])
        self.assertEqual(len(ax.lines), 0)
        self.assertEqual(len(ax.texts), 0)
        self.assertEqual(len(ax.artists), 0)
        self.assertTrue(ax.xaxis.get_visible())
        self.assertTrue(ax.yaxis.get_visible())
        for spine in ax.spines.values():
            self.assertTrue(spine.get_visible())


class WcsAxesDisplayTestCase(lsst.utils.tests.TestCase):
    """Tests for WCS axes at the afwDisplay level."""

    frame = 100  # keep test figures separate from any other test

    def setUp(self):
        afwDisplay.setDefaultBackend("matplotlib")
        # A distinct frame per test so each test gets a fresh figure.
        WcsAxesDisplayTestCase.frame += 1
        self.frame = WcsAxesDisplayTestCase.frame

    def tearDown(self):
        afwDisplay.delAllDisplays()

    @staticmethod
    def makeExposure():
        exposure = afwImage.ExposureF(200, 150)
        exposure.image.array[:] = 1.0
        exposure.setWcs(makeTestWcs())
        return exposure

    def testWcsAxesByDefault(self):
        display = afwDisplay.Display(frame=self.frame)
        display.mtv(self.makeExposure())
        impl = display._impl
        ax = impl._figure.gca()
        self.assertIn(ax, impl._wcsAxesManagers)
        self.assertGreater(len(impl._wcsAxesManagers[ax].artists), 0)
        self.assertFalse(ax.xaxis.get_visible())

    def testUseWcsAxesFalse(self):
        display = afwDisplay.Display(frame=self.frame, useWcsAxes=False)
        display.mtv(self.makeExposure())
        impl = display._impl
        ax = impl._figure.gca()
        self.assertEqual(impl._wcsAxesManagers, {})
        self.assertTrue(ax.xaxis.get_visible())

    def testNoWcsMeansPixelAxes(self):
        display = afwDisplay.Display(frame=self.frame)
        display.mtv(afwImage.ImageF(200, 150))
        impl = display._impl
        ax = impl._figure.gca()
        self.assertEqual(impl._wcsAxesManagers, {})
        self.assertTrue(ax.xaxis.get_visible())

    def testWcsGridOption(self):
        display = afwDisplay.Display(frame=self.frame, wcsGrid=True)
        display.mtv(self.makeExposure())
        impl = display._impl
        ax = impl._figure.gca()
        manager = impl._wcsAxesManagers[ax]
        self.assertIn("Grid=1", manager._plotOptions())

    def testLabelsDoNotOverlapColorbar(self):
        """Numeric labels must be spaced for the axes as finally drawn.

        The colorbar resizes the image axes, and AST must space the
        labels for that final size rather than the full-width axes it
        starts from, or wide decimal labels overlap.
        """
        exposure = afwImage.ExposureF(300, 300)
        exposure.image.array[:] = 1.0
        exposure.setWcs(makeFineTestWcs())

        display = afwDisplay.Display(frame=self.frame)
        display.mtv(exposure)
        fig = display._impl._figure
        ax = fig.gca()
        manager = display._impl._wcsAxesManagers[ax]
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()

        # Numeric tick labels drawn horizontally (the bottom, RA axis).
        boxes = []
        for artist in manager.artists:
            if not isinstance(artist, matplotlib.text.Text):
                continue
            text = artist.get_text()
            if text in ("Right ascension", "Declination"):
                continue
            if any(c.isdigit() for c in text) and artist.get_rotation() % 180 == 0:
                boxes.append(artist.get_window_extent(renderer))
        # Keep the row nearest the bottom of the axes.
        yBottom = min(box.y0 for box in boxes)
        bottom = sorted((box for box in boxes if box.y0 < yBottom + 20),
                        key=lambda box: box.x0)
        self.assertGreater(len(bottom), 1)
        for left, right in zip(bottom, bottom[1:]):
            self.assertLessEqual(left.x1, right.x0,
                                 "adjacent RA labels overlap")

    def testZoomRedraws(self):
        display = afwDisplay.Display(frame=self.frame)
        display.mtv(self.makeExposure())
        impl = display._impl
        ax = impl._figure.gca()
        manager = impl._wcsAxesManagers[ax]
        oldArtists = list(manager.artists)
        display.zoom(4)
        display.pan(100, 75)
        self.assertGreater(len(manager.artists), 0)
        self.assertNotEqual(manager.artists, oldArtists)

    def testErasePreservesWcsAxes(self):
        display = afwDisplay.Display(frame=self.frame)
        display.mtv(self.makeExposure())
        impl = display._impl
        ax = impl._figure.gca()
        manager = impl._wcsAxesManagers[ax]
        astArtists = list(manager.artists)
        axesArtists = list(ax.artists)
        display.dot("+", 100, 75)
        self.assertGreater(len(ax.lines), 0)
        display.erase()
        self.assertEqual(len(ax.lines), 0)
        self.assertEqual(list(ax.artists), axesArtists)
        self.assertEqual(manager.artists, astArtists)

    def testFallbackRestoresPixelAxes(self):
        display = afwDisplay.Display(frame=self.frame, astPlotOptions="NoSuchAttr=1")
        display.mtv(self.makeExposure())
        impl = display._impl
        ax = impl._figure.gca()
        self.assertEqual(impl._wcsAxesManagers, {})
        self.assertTrue(ax.xaxis.get_visible())
        for spine in ax.spines.values():
            self.assertTrue(spine.get_visible())

    def testEraseRemovesPatches(self):
        display = afwDisplay.Display(frame=self.frame)
        display.mtv(self.makeExposure())
        ax = display._impl._figure.gca()
        display.dot("o", 100, 75, size=10)
        self.assertEqual(len(ax.patches), 1)
        display.erase()
        self.assertEqual(len(ax.patches), 0)

    def testRepeatedMtvDoesNotLeak(self):
        display = afwDisplay.Display(frame=self.frame)
        display.mtv(self.makeExposure())
        impl = display._impl
        ax = impl._figure.gca()
        nArtists = len(ax.artists)
        display.mtv(self.makeExposure())
        ax = impl._figure.gca()
        self.assertEqual(len(impl._wcsAxesManagers), 1)
        self.assertEqual(len(ax.artists), nArtists)

    def testUseSexagesimalRedraws(self):
        display = afwDisplay.Display(frame=self.frame)
        display.mtv(self.makeExposure())
        impl = display._impl
        ax = impl._figure.gca()
        manager = impl._wcsAxesManagers[ax]

        def hasColon():
            return any(":" in a.get_text() for a in manager.artists
                       if isinstance(a, matplotlib.text.Text))

        self.assertFalse(hasColon())
        display.useSexagesimal(True)
        self.assertTrue(hasColon())

    def testCloseReleasesManagers(self):
        display = afwDisplay.Display(frame=self.frame)
        display.mtv(self.makeExposure())
        impl = display._impl
        impl._close()
        self.assertEqual(impl._wcsAxesManagers, {})


class DisplayMatplotlibTestCase(unittest.TestCase):

    def setUp(self):
        pass

    def tearDown(self):
        pass

    def testSetAfwDisplayBackend(self):
        """Set the default backend to this package"""
        afwDisplay.setDefaultBackend("matplotlib")

    def testHighestMaskPlane(self):
        """A mask that uses all of the 32 bits of its pixels is drawn."""
        planes = {f"PLANE{bit}": bit for bit in range(32)}
        mask = afwImage.Mask(lsst.geom.Extent2I(6, 5), planes)
        mask.array[1, 2] = 1
        mask.array[3, 4] = np.iinfo(np.int32).min
        maskedImage = afwImage.makeMaskedImage(afwImage.ImageF(mask.getBBox()), mask)
        for fast in (False, True):
            with self.subTest(fastMaskDisplay=fast):
                figure = matplotlib.figure.Figure()
                FigureCanvasAgg(figure)
                display = afwDisplay.Display(figure, backend="matplotlib", fastMaskDisplay=fast)
                display.mtv(maskedImage)
                drawn = figure.gca().get_images()[-1].get_array()
                if not fast:
                    drawn = drawn[:, :, 3]  # the alpha channel
                self.assertEqual({tuple(index) for index in np.argwhere(drawn).tolist()},
                                 {(1, 2), (3, 4)})

    def testSetImageColormap(self):
        """This is a stand-in for an eventual testcase for changing image
        colormap.

        The basic outline should look something like:

        afwDisplay.setDefaultBackend("matplotlib")
        display = afwDisplay.Display()
        display.setImageColormap('viridis')
        assert display._image_colormap == 'viridis'
        """
        pass


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
