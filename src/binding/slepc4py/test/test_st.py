from slepc4py import SLEPc
from petsc4py import PETSc
import unittest

# --------------------------------------------------------------------


def record_shift(st, sigma, shifts):
    shifts.append(sigma)


class TestSTShiftCallback(unittest.TestCase):
    def setUp(self):
        n = 10
        self.A = PETSc.Mat().createAIJ([n, n], nnz=1, comm=PETSc.COMM_WORLD)
        rstart, rend = self.A.getOwnershipRange()
        for i in range(rstart, rend):
            self.A[i, i] = i + 1
        self.A.assemble()
        self.eps = SLEPc.EPS().create(PETSc.COMM_WORLD)
        self.eps.setOperators(self.A)
        self.eps.setProblemType(SLEPc.EPS.ProblemType.HEP)
        self.eps.setTarget(2.5)
        self.eps.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
        self.st = self.eps.getST()
        self.st.setType(SLEPc.ST.Type.SINVERT)

    def tearDown(self):
        self.eps.destroy()
        self.A.destroy()
        self.eps = None
        self.st = None
        self.A = None
        PETSc.garbage_cleanup()

    def testShiftAtSetUp(self):
        shifts = []
        self.st.setShiftCallback(record_shift, args=(shifts,))
        self.eps.setUp()
        self.assertEqual(shifts, [2.5])

    def testShiftChange(self):
        shifts = []
        self.st.setShiftCallback(record_shift, args=(shifts,))
        self.eps.setUp()
        self.st.setShift(4.5)
        self.assertEqual(shifts, [2.5, 4.5])

    def testRemoveCallback(self):
        shifts = []
        self.st.setShiftCallback(record_shift, args=(shifts,))
        self.st.setShiftCallback(None)
        self.eps.setUp()
        self.assertEqual(shifts, [])


# --------------------------------------------------------------------

if __name__ == '__main__':
    unittest.main()
