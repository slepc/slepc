from slepc4py import SLEPc
from petsc4py import PETSc
import unittest
import math

# --------------------------------------------------------------------


def create_laplacian(eps, scale=1.0):
    # 1-D Laplacian with homogeneous Dirichlet conditions on the grid of the EPS DM
    A = eps.getDM().createMat()
    n = A.getSize()[0]
    h = 1.0 / (n + 1)
    rstart, rend = A.getOwnershipRange()
    for i in range(rstart, rend):
        if i > 0:
            A[i, i - 1] = -scale / h**2
        A[i, i] = 2 * scale / h**2
        if i < n - 1:
            A[i, i + 1] = -scale / h**2
    A.assemble()
    return A, None


def exact_eigenvalues(n, nev, scale=1.0):
    h = 1.0 / (n + 1)
    return [
        scale * 4 / h**2 * math.sin(k * math.pi * h / 2) ** 2 for k in range(1, nev + 1)
    ]


class TestEPSGridSequence(unittest.TestCase):
    def setUp(self):
        self.dm = PETSc.DMDA().create(sizes=[9], stencil_width=1, comm=PETSc.COMM_WORLD)
        self.eps = SLEPc.EPS().create(PETSc.COMM_WORLD)
        self.eps.setProblemType(SLEPc.EPS.ProblemType.HEP)
        self.eps.setWhichEigenpairs(SLEPc.EPS.Which.SMALLEST_REAL)
        self.eps.setDimensions(3)

    def tearDown(self):
        self.eps.destroy()
        self.dm.destroy()
        self.eps = None
        self.dm = None
        PETSc.garbage_cleanup()

    def checkEigenvalues(self, scale=1.0):
        A, B = self.eps.getOperators()
        self.assertIsNone(B)
        n = A.getSize()[0]
        nev = self.eps.getDimensions()[0]
        self.assertGreaterEqual(self.eps.getConverged(), nev)
        for i, exact in enumerate(exact_eigenvalues(n, nev, scale)):
            value = self.eps.getEigenvalue(i).real
            self.assertAlmostEqual(value / exact, 1.0, places=6)
        return n

    def testDM(self):
        self.assertIsNone(self.eps.getDM())
        self.eps.setDM(self.dm)
        dm = self.eps.getDM()
        self.assertEqual(dm.getDimension(), 1)
        self.assertEqual(dm.handle, self.dm.handle)

    def testCreateOperators(self):
        self.eps.setDM(self.dm)
        self.eps.setCreateOperators(create_laplacian, kargs={'scale': 2.0})
        createoperators, args, kargs = self.eps.getCreateOperators()
        self.assertIs(createoperators, create_laplacian)
        self.assertEqual(args, ())
        self.assertEqual(kargs, {'scale': 2.0})
        self.eps.solve()
        self.assertEqual(self.checkEigenvalues(scale=2.0), 9)

    def testGridSequence(self):
        self.assertEqual(self.eps.getGridSequence(), 0)
        self.eps.setDM(self.dm)
        self.eps.setCreateOperators(create_laplacian)
        self.eps.setGridSequence(2)
        self.assertEqual(self.eps.getGridSequence(), 2)
        self.eps.solve()
        self.assertEqual(self.checkEigenvalues(), 33)
        A, _ = self.eps.getOperators()
        self.assertEqual(self.eps.getDM().createGlobalVec().getSize(), A.getSize()[0])


# --------------------------------------------------------------------

if __name__ == '__main__':
    unittest.main()
