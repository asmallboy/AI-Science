"""Synthetic unit tests only, no astronomical target data."""
import numpy as np
from scipy.spatial import Delaunay
import injection
from methods import four_epochs, energy_window, count_distribution, angle_weighted_fraction
from spectrum import dop, air, coverage, tsmooth, matched


def test_all():
    a = np.array([[0., 0.], [6., 6.]])
    b = a + [.6, 0.]
    hull = Delaunay([[-2,-2], [-2,8], [8,-2], [8,8]])
    i, j, motion, old = four_epochs(a,b,[(a+[.3,0.],hull),(a+[.45,0.],hull)],
                                    [0,20,10,15],[1,1],[1,1])
    assert len(i)==2 and np.allclose(motion, [30,0]) and not old.any()
    f, opt, lo, hi, none = energy_window([3,4,7],[0,0,1],13)
    assert np.allclose([f,opt,lo,hi],[5,-7,-19,5]) and not none
    assert energy_window([3,4,7],[0,0,1],4)[4]
    assert np.allclose(count_distribution([.5,.25]),[.375,.5,.125])
    assert angle_weighted_fraction([5,50],[True,False],10)>.95
    assert abs(dop(-200)*dop(200)-1)<1.e-12
    assert air(6500)<6500
    w = np.linspace(4700,9100,3600)
    flux = 1 - .45*np.exp(-.5*((w-6550)/2.)**2)
    tpl = tsmooth(w,flux,False)
    _, num, den = matched(w,flux,np.full_like(w,.03),tpl,np.array([-200,0,200]))
    assert (num.sum(0) / np.sqrt(den.sum(0))).argmax() == 1
    rng = np.random.default_rng(1)
    fields = [(rng.normal(100,1,(101,101)), .1, 40, [[50.,50.]], np.eye(2)[None,:,:]*10,
               200.,2.,.005,t) for t in [0,21,8,17]]
    injection.configure(fields)
    assert np.array_equal(injection.trial(30,23.5,0,rng), [1,1,1,0,1,0,1,0,1,0])
    print('Synthetic checks passed.')


if __name__ == '__main__':
    test_all()
