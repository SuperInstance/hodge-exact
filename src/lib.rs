//! Exact Hodge decomposition on a simplicial complex, over the rationals.
//!
//! An edge cochain splits orthogonally into exact (gradient of a vertex
//! potential) + coexact (curl of a triangle cochain) + harmonic. Over Q
//! with i128 rationals the split is exact: components sum to the input,
//! pairwise inner products are exactly zero, and harmonic dimension
//! equals the first Betti number. No tolerances anywhere.
//!
//! ```
//! use hodge_exact::{Complex, Rational};
//! // triangle cycle, no filled face: b1 = 1
//! let c = Complex::new(3, vec![(0,1),(1,2),(2,0)], vec![]);
//! assert_eq!(c.betti(), (1, 1));
//! let f = vec![Rational::from_int(1), Rational::from_int(0), Rational::from_int(0)];
//! let h = c.hodge(&f);
//! assert!(h.verify(&f));
//! ```
#![forbid(unsafe_code)]
#![allow(
    clippy::needless_range_loop,
    clippy::type_complexity,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::ptr_arg
)]

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Rational {
    pub num: i128,
    pub den: i128,
}
fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    if a == 0 {
        1
    } else {
        a
    }
}
impl Rational {
    pub fn new(num: i128, den: i128) -> Self {
        assert!(den != 0);
        let g = gcd(num, den);
        let (mut n, mut d) = (num / g, den / g);
        if d < 0 {
            n = -n;
            d = -d;
        }
        Self { num: n, den: d }
    }
    pub fn from_int(n: i128) -> Self {
        Self { num: n, den: 1 }
    }
    pub fn zero() -> Self {
        Self::from_int(0)
    }
    pub fn is_zero(&self) -> bool {
        self.num == 0
    }
}
impl std::ops::Add for Rational {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Rational::new(self.num * o.den + o.num * self.den, self.den * o.den)
    }
}
impl std::ops::Sub for Rational {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        self + Rational::new(-o.num, o.den)
    }
}
impl std::ops::Mul for Rational {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Rational::new(self.num * o.num, self.den * o.den)
    }
}
impl std::ops::Div for Rational {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        Rational::new(self.num * o.den, self.den * o.num)
    }
}
impl std::ops::Neg for Rational {
    type Output = Self;
    fn neg(self) -> Self {
        Rational::new(-self.num, self.den)
    }
}
impl std::fmt::Display for Rational {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        if self.den == 1 {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}

type Matrix = Vec<Vec<Rational>>; // rows

fn rank(m: &Matrix) -> usize {
    let mut a = m.clone();
    let (rows, cols) = (a.len(), if a.is_empty() { 0 } else { a[0].len() });
    let mut r = 0;
    for c in 0..cols {
        if let Some(p) = (r..rows).find(|&i| !a[i][c].is_zero()) {
            a.swap(r, p);
            let piv = a[r][c];
            for i in 0..rows {
                if i != r && !a[i][c].is_zero() {
                    let f = a[i][c] / piv;
                    for j in c..cols {
                        a[i][j] = a[i][j] - f * a[r][j];
                    }
                }
            }
            r += 1;
            if r == rows {
                break;
            }
        }
    }
    r
}

/// Independent columns of `cols` (each a vector), via rank growth.
fn independent(cols: &[Vec<Rational>]) -> Vec<Vec<Rational>> {
    let mut chosen: Vec<Vec<Rational>> = Vec::new();
    for c in cols {
        let mut trial = chosen.clone();
        trial.push(c.clone());
        // matrix with these as columns -> rows
        let rows: Matrix = (0..c.len())
            .map(|i| trial.iter().map(|v| v[i]).collect())
            .collect();
        if rank(&rows) > chosen.len() {
            chosen.push(c.clone());
        }
    }
    chosen
}

/// Orthogonal projection of f onto span(cols), exactly.
fn project(cols: &[Vec<Rational>], f: &[Rational]) -> Vec<Rational> {
    let basis = independent(cols);
    let n = f.len();
    if basis.is_empty() {
        return vec![Rational::zero(); n];
    }
    let m = basis.len();
    // normal equations G x = A^T f, G invertible on independent basis
    let mut g: Matrix = (0..m)
        .map(|i| {
            (0..m)
                .map(|j| {
                    (0..n)
                        .map(|k| basis[i][k] * basis[j][k])
                        .fold(Rational::zero(), |a, b| a + b)
                })
                .collect()
        })
        .collect();
    let mut rhs: Vec<Rational> = (0..m)
        .map(|i| {
            (0..n)
                .map(|k| basis[i][k] * f[k])
                .fold(Rational::zero(), |a, b| a + b)
        })
        .collect();
    // Gauss-Jordan
    for c in 0..m {
        let p = (c..m)
            .find(|&i| !g[i][c].is_zero())
            .expect("Gram invertible");
        g.swap(c, p);
        rhs.swap(c, p);
        let piv = g[c][c];
        for j in 0..m {
            g[c][j] = g[c][j] / piv;
        }
        rhs[c] = rhs[c] / piv;
        for i in 0..m {
            if i != c && !g[i][c].is_zero() {
                let fct = g[i][c];
                for j in 0..m {
                    g[i][j] = g[i][j] - fct * g[c][j];
                }
                rhs[i] = rhs[i] - fct * rhs[c];
            }
        }
    }
    (0..n)
        .map(|k| {
            (0..m)
                .map(|i| rhs[i] * basis[i][k])
                .fold(Rational::zero(), |a, b| a + b)
        })
        .collect()
}

pub struct Complex {
    pub n_vertices: usize,
    pub edges: Vec<(usize, usize)>, // oriented tail -> head
    pub triangles: Vec<(usize, usize, usize)>,
}
pub struct Hodge {
    pub exact: Vec<Rational>,
    pub coexact: Vec<Rational>,
    pub harmonic: Vec<Rational>,
}
impl Hodge {
    /// Exact verification: sum equals f, pairwise orthogonal. No epsilon.
    pub fn verify(&self, f: &[Rational]) -> bool {
        let dot = |a: &[Rational], b: &[Rational]| {
            a.iter()
                .zip(b)
                .map(|(x, y)| *x * *y)
                .fold(Rational::zero(), |s, t| s + t)
        };
        f.iter()
            .enumerate()
            .all(|(i, v)| self.exact[i] + self.coexact[i] + self.harmonic[i] == *v)
            && dot(&self.exact, &self.coexact).is_zero()
            && dot(&self.exact, &self.harmonic).is_zero()
            && dot(&self.coexact, &self.harmonic).is_zero()
    }
}
impl Complex {
    pub fn new(
        n_vertices: usize,
        edges: Vec<(usize, usize)>,
        triangles: Vec<(usize, usize, usize)>,
    ) -> Self {
        Self {
            n_vertices,
            edges,
            triangles,
        }
    }
    fn edge_index(&self, a: usize, b: usize) -> Option<(usize, i128)> {
        self.edges.iter().enumerate().find_map(|(i, &(u, v))| {
            if u == a && v == b {
                Some((i, 1))
            } else if u == b && v == a {
                Some((i, -1))
            } else {
                None
            }
        })
    }
    /// Columns of d0 = B1^T: gradient of each vertex basis potential.
    fn exact_cols(&self) -> Vec<Vec<Rational>> {
        (0..self.n_vertices)
            .map(|v| {
                self.edges
                    .iter()
                    .map(|&(a, b)| Rational::from_int((b == v) as i128 - (a == v) as i128))
                    .collect()
            })
            .collect()
    }
    /// Columns of d1^T: boundary circulation of each triangle.
    fn coexact_cols(&self) -> Vec<Vec<Rational>> {
        self.triangles
            .iter()
            .map(|&(a, b, c)| {
                let mut col = vec![Rational::zero(); self.edges.len()];
                for (u, v) in [(a, b), (b, c), (c, a)] {
                    if let Some((i, sign)) = self.edge_index(u, v) {
                        col[i] = col[i] + Rational::from_int(sign);
                    }
                }
                col
            })
            .collect()
    }
    /// (b0, b1) over Q.
    pub fn betti(&self) -> (usize, usize) {
        let b1_rank = {
            // B1 rows = vertices, cols = edges
            let rows: Matrix = (0..self.n_vertices)
                .map(|v| {
                    self.edges
                        .iter()
                        .map(|&(a, b)| Rational::from_int((a == v) as i128 - (b == v) as i128))
                        .collect()
                })
                .collect();
            if self.edges.is_empty() {
                0
            } else {
                rank(&rows)
            }
        };
        let b2_rank = {
            let cols = self.coexact_cols();
            if cols.is_empty() || self.edges.is_empty() {
                0
            } else {
                let rows: Matrix = (0..self.edges.len())
                    .map(|i| cols.iter().map(|c| c[i]).collect())
                    .collect();
                rank(&rows)
            }
        };
        let b0 = self.n_vertices - b1_rank;
        let b1 = self.edges.len() - b1_rank - b2_rank;
        (b0, b1)
    }
    pub fn hodge(&self, f: &[Rational]) -> Hodge {
        assert_eq!(f.len(), self.edges.len());
        let exact = project(&self.exact_cols(), f);
        let rest: Vec<Rational> = f.iter().zip(&exact).map(|(a, b)| *a - *b).collect();
        let coexact = project(&self.coexact_cols(), &rest);
        let harmonic: Vec<Rational> = rest.iter().zip(&coexact).map(|(a, b)| *a - *b).collect();
        Hodge {
            exact,
            coexact,
            harmonic,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn r(n: i128) -> Rational {
        Rational::from_int(n)
    }
    #[test]
    fn betti_numbers() {
        let cycle = Complex::new(3, vec![(0, 1), (1, 2), (2, 0)], vec![]);
        assert_eq!(cycle.betti(), (1, 1));
        let filled = Complex::new(3, vec![(0, 1), (1, 2), (2, 0)], vec![(0, 1, 2)]);
        assert_eq!(filled.betti(), (1, 0));
        let square = Complex::new(4, vec![(0, 1), (1, 2), (2, 3), (3, 0)], vec![]);
        assert_eq!(square.betti(), (1, 1));
        let two = Complex::new(4, vec![(0, 1), (2, 3)], vec![]);
        assert_eq!(two.betti(), (2, 0));
        // figure eight: two cycles sharing a vertex, b1=2
        let eight = Complex::new(
            5,
            vec![(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)],
            vec![],
        );
        assert_eq!(eight.betti(), (1, 2));
    }
    #[test]
    fn hodge_exact_on_filled_square() {
        // square with diagonal, two triangles: b1=0, harmonic must vanish
        let c = Complex::new(
            4,
            vec![(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)],
            vec![(0, 1, 2), (0, 2, 3)],
        );
        let f = vec![r(1), r(2), r(-1), r(3), Rational::new(1, 2)];
        let h = c.hodge(&f);
        assert!(h.verify(&f));
        assert!(h.harmonic.iter().all(|x| x.is_zero()));
    }
    #[test]
    fn harmonic_is_cycle_flow() {
        let c = Complex::new(4, vec![(0, 1), (1, 2), (2, 3), (3, 0)], vec![]);
        // pure circulation is harmonic
        let f = vec![r(2), r(2), r(2), r(2)];
        let h = c.hodge(&f);
        assert!(h.verify(&f));
        assert_eq!(h.harmonic, f);
        assert!(h.exact.iter().all(|x| x.is_zero()));
        // gradient field is exact
        let g = vec![r(1), r(1), r(1), r(-3)]; // potentials 0,1,2,3 around cycle
        let h = c.hodge(&g);
        assert!(h.verify(&g));
        assert!(h.harmonic.iter().all(|x| x.is_zero()));
    }
}
