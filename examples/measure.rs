//! Single-run timings and accuracy numbers quoted in the README.
//! Run: `cargo run --release --example measure`
use lau_electromagnetism::agent_field::{simulate_agent_interactions, Agent};
use lau_electromagnetism::lorentz::{cyclotron_frequency, Particle};
use lau_electromagnetism::magnetostatics::{biot_savart_segment, WireElement};
use lau_electromagnetism::{Vec3, ELECTRON_MASS, E_CHARGE};
use std::hint::black_box;
use std::time::Instant;

fn main() {
    // 1. Boris pusher: electron, v = 1e6 m/s, B = 1 T, 100 steps per gyration.
    let b = Vec3::new(0.0, 0.0, 1.0);
    let w = cyclotron_frequency(-E_CHARGE, 1.0, ELECTRON_MASS);
    let dt = 2.0 * std::f64::consts::PI / w / 100.0;
    let mut p = Particle::electron(Vec3::zeros(), Vec3::new(1e6, 0.0, 0.0));
    let n = 10_000_000;
    let t = Instant::now();
    for _ in 0..n {
        p = p.step_boris(&Vec3::zeros(), black_box(&b), dt);
    }
    let s = t.elapsed().as_secs_f64();
    println!(
        "boris: {n} steps in {s:.3} s = {:.1} Msteps/s; |v| rel drift {:.2e}; |x| after {} turns {:.3e} m",
        n as f64 / s / 1e6,
        (p.speed() - 1e6).abs() / 1e6,
        n / 100,
        p.position.norm()
    );

    // 2. Exact segment Biot-Savart.
    let wire = WireElement::new(Vec3::new(0.0, 0.0, -1.0), Vec3::new(0.0, 0.0, 1.0), 1.0);
    let n = 10_000_000;
    let mut acc = Vec3::zeros();
    let t = Instant::now();
    for i in 0..n {
        acc += biot_savart_segment(&wire, black_box(Vec3::new(1.0 + i as f64 * 1e-9, 0.0, 0.0)));
    }
    let s = t.elapsed().as_secs_f64();
    println!(
        "biot_savart_segment: {:.1} M calls/s (checksum {:.3e})",
        n as f64 / s / 1e6,
        acc.norm()
    );

    // 3. Agent analogy, N = 100, direct O(N²) per step.
    let mut agents: Vec<Agent> = (0..100)
        .map(|i| {
            let a = i as f64 * 0.7;
            Agent::new(
                &format!("a{i}"),
                Vec3::new(a.cos() * (1.0 + i as f64 * 0.01), a.sin(), 0.0),
                1e-6,
                1.0,
            )
        })
        .collect();
    let steps = 200;
    let t = Instant::now();
    simulate_agent_interactions(&mut agents, 1e-4, steps);
    let s = t.elapsed().as_secs_f64();
    println!(
        "agents N=100: {steps} steps in {s:.3} s = {:.0} steps/s",
        steps as f64 / s
    );
}
