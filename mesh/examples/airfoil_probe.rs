use fluidcraft_mesh::airfoil::*;
use fluidcraft_mesh::{gmsh, quality};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut s = AirfoilSpec::new("0012", 1.0);
    s.around = a.get(1).map_or(120, |v| v.parse().unwrap());
    s.radius = a.get(2).map_or(50.0, |v| v.parse().unwrap());
    s.first = a.get(3).map_or(1e-5, |v| v.parse().unwrap());
    s.growth = a.get(4).map_or(1.15, |v| v.parse().unwrap());
    let g = generate(&s).unwrap();
    let m = gmsh::parse(&g.msh, 0.01).unwrap();
    println!("{}", quality::check(&m).to_string().lines().filter(|l| l.starts_with("non-orth") || l.starts_with("skew") || l.starts_with("volume change") || l.starts_with("aspect")).collect::<Vec<_>>().join(" ; "));
}
