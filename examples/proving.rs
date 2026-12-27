use hodge_exact::{Complex, Rational};
fn main() {
    let c = Complex::new(
        4,
        vec![(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)],
        vec![(0, 1, 2)],
    );
    let f: Vec<Rational> = [1, 2, -1, 3, 1]
        .iter()
        .map(|&n| Rational::from_int(n))
        .collect();
    let h = c.hodge(&f);
    println!(
        "betti={:?} exact={:?} coexact={:?} harmonic={:?} verify={}",
        c.betti(),
        h.exact.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
        h.coexact.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
        h.harmonic.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
        h.verify(&f)
    );
}
