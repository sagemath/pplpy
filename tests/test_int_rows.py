import unittest

from ppl import (Variable, C_Polyhedron, NNC_Polyhedron, Constraint_System,
                 Generator_System, point)


def expected_rows(system, dimension, last):
    # `last` reads the inhomogeneous term or the divisor of a row
    return [(r.type(), tuple(int(c) for c in r.coefficients())
             + (0,) * (dimension - r.space_dimension()), last(r))
            for r in system]


def con_last(c):
    return int(c.inhomogeneous_term())


def gen_last(g):
    return int(g.divisor()) if g.type() in ('point', 'closure_point') else None


def check_rows(test, system, last):
    n = system.space_dimension()
    rows = system.int_rows()
    test.assertEqual(rows, expected_rows(system, n, last))
    for (_, coeffs, other), row in zip(rows, system):
        test.assertIn(type(other), (int, type(None)))
        test.assertTrue(all(type(c) is int for c in coeffs))
        test.assertEqual(row.int_coefficients(), coeffs)
        test.assertTrue(all(type(c) is int for c in row.int_coefficients()))
        d = row.space_dimension()
        test.assertEqual(row.int_coefficients(d + 2), coeffs[:d] + (0, 0))
        if d > 0:
            test.assertRaises(ValueError, row.int_coefficients, d - 1)


class TestIntRows(unittest.TestCase):
    def test_c_polyhedron(self):
        x = Variable(0)
        p = C_Polyhedron(2, 'universe')
        p.add_constraint(x >= 1)
        cs = p.minimized_constraints()
        gs = p.minimized_generators()
        self.assertEqual(len(cs.int_rows()) + len(gs.int_rows()), 4)
        self.assertIn('line', [r[0] for r in gs.int_rows()])
        check_rows(self, cs, con_last)
        check_rows(self, gs, gen_last)

    def test_nnc_polyhedron(self):
        x = Variable(0)
        y = Variable(1)
        p = NNC_Polyhedron(2, 'universe')
        p.add_constraint(x > 0)
        p.add_constraint(3*x + 2*y == 7)
        cs = p.minimized_constraints()
        gs = p.minimized_generators()
        self.assertEqual(len(cs.int_rows()) + len(gs.int_rows()), 5)
        types = [r[0] for r in cs.int_rows()]
        self.assertIn('strict_inequality', types)
        self.assertIn('equality', types)
        self.assertIn('closure_point', [r[0] for r in gs.int_rows()])
        check_rows(self, cs, con_last)
        check_rows(self, gs, gen_last)

    def test_long_boundary(self):
        x = Variable(0)
        y = Variable(1)
        z = Variable(2)
        c = (2**63 - 1)*x - 2**63*y + 2**63 >= 0
        self.assertEqual(c.int_coefficients(), (2**63 - 1, -2**63))
        cs = Constraint_System(c)
        self.assertEqual(cs.int_rows(),
                         [('nonstrict_inequality',
                           (2**63 - 1, -2**63), 2**63)])
        check_rows(self, cs, con_last)
        g = point((2**63 - 1)*x - 2**63*y + 2**64*z, 2**63)
        self.assertEqual(g.int_coefficients(), (2**63 - 1, -2**63, 2**64))
        gs = Generator_System(g)
        self.assertEqual(gs.int_rows(),
                         [('point', (2**63 - 1, -2**63, 2**64), 2**63)])
        check_rows(self, gs, gen_last)

    def test_empty(self):
        self.assertEqual(Constraint_System().int_rows(), [])
        self.assertEqual(Generator_System().int_rows(), [])


if __name__ == '__main__':
    unittest.main()
