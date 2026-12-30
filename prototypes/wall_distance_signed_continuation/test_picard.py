"""Reproducible checks for the research model; no production gate change."""
import tempfile
import unittest
from pathlib import Path
import numpy as np
from picard import weights, assemble, residual, cube_reduction
from solve import SignedAD


class PicardTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        n = 8
        self.n = n
        prefix = str(Path(self.temp.name) / "plane")
        z,y,x = np.indices((n,)*3)
        mask = np.ones((n,)*3, dtype=np.uint8)
        mask[1:-1,1:-1,1:-1] = 0
        mask.tofile(prefix+".mask")
        self.q = (2.+x).ravel()
        (self.q*2/(n-1)).tofile(prefix+".initial")
        self.p = SignedAD(n,prefix)

    def test_linear_plane_exact_all_four(self):
        for direction in ("signed","face"):
            for diffusion in ("constant","distance"):
                with self.subTest(direction=direction,diffusion=diffusion):
                    np.testing.assert_allclose(residual(self.p,self.q,direction,diffusion,.1),0,atol=1e-14)

    def test_historical_endpoint_and_matrix(self):
        rng=np.random.default_rng(42)
        q=self.q+rng.normal(0,.1,self.q.shape)
        np.testing.assert_allclose(residual(self.p,q,"signed","constant",.1),
                                   self.p.residual(q,0),atol=2e-14)
        for direction in ("signed","face"):
            for diffusion in ("constant","distance"):
                w=weights(self.p,q,direction,diffusion,.1)
                self.assertTrue(np.all(w>=0))
                A,b=assemble(self.p,w,q)
                np.testing.assert_allclose(A@q[self.p.ids]-b,
                    residual(self.p,q,direction,diffusion,.1),atol=2e-14)

    def test_diffusion_change_only(self):
        for direction in ("signed","face"):
            wd=weights(self.p,self.q,direction,"distance",.1)
            wc=weights(self.p,self.q,direction,"constant",.1)
            np.testing.assert_allclose(wd-wc,np.broadcast_to((.1*self.q[self.p.ids]-.08)[:,None],wd.shape))

    def test_symmetry_rejects_non_symmetric_fixed_data(self):
        with self.assertRaisesRegex(ValueError,"fixed data"):
            cube_reduction(self.p)

    def test_symmetry_row_equivalence(self):
        n=self.n
        prefix=str(Path(self.temp.name)/"cube")
        indices=np.indices((n,)*3)
        q=(1+np.sqrt(np.sum((indices-(n-1)/2)**2,axis=0))).ravel()
        (q*2/(n-1)).tofile(prefix+".initial")
        self.p.kind.tofile(prefix+".mask")
        full=SignedAD(n,prefix)
        p, inverse, field=cube_reduction(full)
        w=weights(p,field,"signed","constant",.1)
        A,b=assemble(p,w,field)
        np.testing.assert_allclose(A@field[p.ids]-b,
            residual(p,field,"signed","constant",.1),atol=2e-14)
        np.testing.assert_allclose(residual(p,field,"signed","constant",.1)[inverse],
            residual(full,field,"signed","constant",.1),atol=2e-14)

if __name__=="__main__":
    unittest.main()
