import math
import unittest

import numpy as np
from shapely.geometry import Point

from kneebrace.config import KNEE_CENTRE, Design
from kneebrace.kinematics import FourBar, point_to_thigh, to_shank, to_thigh


class FourBarTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.design = Design()
        cls.linkage = FourBar.from_params(cls.design.hinge)
        cls.angles = cls.design.sweep(1.)

    def test_range_of_motion(self):
        self.assertEqual(self.design.flexion_range_deg, 135)

    def test_links_keep_their_length(self):
        _, t1, t2 = self.linkage.solve(self.angles)
        lengths = self.linkage.link_lengths
        np.testing.assert_allclose(np.linalg.norm(t1 - self.linkage.S1, axis=1), lengths['A'], atol=1e-9)
        np.testing.assert_allclose(np.linalg.norm(t2 - self.linkage.S2, axis=1), lengths['B'], atol=1e-9)

    def test_links_are_interchangeable(self):
        """One part number for all four links."""
        lengths = self.linkage.link_lengths
        self.assertAlmostEqual(lengths['A'], lengths['B'], places=2)

    def test_model_pose_has_no_shift(self):
        np.testing.assert_allclose(self.linkage.solve([0.])[0][0], 0, atol=1e-9)

    def test_motion_is_continuous(self):
        """The solver stays on one assembly branch."""
        shift = self.linkage.solve(self.angles)[0]
        self.assertLess(np.linalg.norm(np.diff(shift, axis=0), axis=1).max(), 1.)

    def test_links_never_line_up(self):
        self.assertGreater(self.linkage.link_angle_sine(self.angles).min(), .5)

    def test_shank_pose_closes_the_loop(self):
        """In the thigh frame each shank pivot stays one link length away from its thigh pivot."""
        for angle in self.angles[::15]:
            turn, offset = self.linkage.shank_pose(angle)
            for link, (shank, thigh) in dict(A=('S1', 'T1'), B=('S2', 'T2')).items():
                moved = turn @ (self.linkage.pivot(shank) + KNEE_CENTRE) + offset
                distance = np.linalg.norm(moved - self.linkage.pivot(thigh) - KNEE_CENTRE)
                self.assertAlmostEqual(distance, self.linkage.link_lengths[link], places=6)

    def test_rotation_centre_is_at_rest(self):
        """The point of the shank at the instant centre does not move during a small turn."""
        step = 1e-3
        for angle in (-30., 0., 45., 90.):
            shift, shift_next = self.linkage.solve([angle, angle + step])[0]
            centre = self.linkage.rotation_centre(angle, shift)
            on_shank = np.array(to_shank(Point(centre), angle, shift).coords[0])
            speed = np.linalg.norm(point_to_thigh(on_shank, angle + step, shift_next) - centre) / math.radians(step)
            self.assertLess(speed, .01)

    def test_frames_are_inverse(self):
        shift = self.linkage.solve([60.])[0][0]
        back = to_thigh(to_shank(Point(12, -7), 60., shift), 60., shift)
        self.assertLess(back.distance(Point(12, -7)), 1e-9)


if __name__ == '__main__':
    unittest.main()
