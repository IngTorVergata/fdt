//! `fdt-calc`: the formulas of the course from the command line, for checking exercises.
//!
//! ```text
//! cargo run -p fdt-calc -- erlang-b 10 17
//! cargo run -p fdt-calc -- help
//! ```

use fdt_arq::Protocol;
use fdt_math::{db, from_db};
use fdt_propagation::Area;

/// (name, arguments, description, implementation)
type Cmd = (&'static str, &'static str, &'static str, fn(&[f64]) -> String);

fn commands() -> Vec<Cmd> {
    vec![
        ("erlang-b", "A N", "blocking of N circuits offered A Erlang", |a| {
            format!("B = {:.6}", fdt_queueing::erlang_b(a[0], a[1] as u32))
        }),
        ("circuits", "A B", "circuits for blocking <= B", |a| {
            format!("N = {}", fdt_queueing::circuits_for(a[0], a[1]))
        }),
        ("traffic", "N B", "Erlang that N circuits carry at blocking B", |a| {
            format!("A = {:.4} Erl", fdt_queueing::traffic_for(a[0] as u32, a[1]))
        }),
        ("erlang-c", "A C", "probability of waiting in M/M/C", |a| {
            format!("C = {:.6}", fdt_queueing::erlang_c(a[0], a[1] as u32))
        }),
        (
            "engset",
            "K C beta",
            "K sources, C servers, beta Erl per idle source",
            |a| {
                let (k, c) = (a[0] as u64, a[1] as u64);
                format!(
                    "time congestion {:.6}, call congestion {:.6}",
                    fdt_queueing::engset_time_congestion(k, c, a[2]),
                    fdt_queueing::engset_call_congestion(k, c, a[2])
                )
            },
        ),
        ("mm1", "lambda mu", "M/M/1 indices", |a| {
            let q = fdt_queueing::Mm1 { lambda: a[0], mu: a[1] };
            format!(
                "rho {:.4}  L {:.4}  Lq {:.4}  W {:.4}  Wq {:.4}",
                q.rho(),
                q.l(),
                q.lq(),
                q.w(),
                q.wq()
            )
        }),
        ("mmc", "lambda mu c", "M/M/C indices", |a| {
            let q = fdt_queueing::Mmc {
                lambda: a[0],
                mu: a[1],
                c: a[2] as u32,
            };
            format!("Wq {:.4}  W {:.4}  L {:.4}", q.wq(), q.w(), q.l())
        }),
        ("mm1k", "lambda mu K", "M/M/1 with K places: loss and delay", |a| {
            let q = fdt_queueing::Mm1k {
                lambda: a[0],
                mu: a[1],
                k: a[2] as u32,
            };
            format!("loss {:.6}  L {:.4}  W {:.4}", q.loss(), q.l(), q.w())
        }),
        (
            "mg1",
            "lambda E[S] E[S2]",
            "M/G/1 mean wait (Pollaczek-Khinchine)",
            |a| {
                format!(
                    "Wq = {:.6}, W = {:.6}",
                    fdt_queueing::mg1_wait(a[0], a[1], a[2]),
                    fdt_queueing::mg1_wait(a[0], a[1], a[2]) + a[1]
                )
            },
        ),
        ("overflow", "A N n2", "overflow of A from N circuits on n2 more", |a| {
            let (m, v) = fdt_queueing::overflow_moments(a[0], a[1] as u32);
            format!(
                "mean {m:.4}, variance {v:.4}, blocking on {} more: {:.4} (Poisson would say {:.4})",
                a[2],
                fdt_queueing::overflow_blocking(m, v, a[2] as u32),
                fdt_queueing::erlang_b(m, a[2] as u32)
            )
        }),
        ("shannon", "B_hz SNR_dB", "AWGN capacity", |a| {
            format!(
                "C = {:.4e} bit/s",
                fdt_modulation::shannon_capacity(a[0], from_db(a[1]))
            )
        }),
        ("ebn0min", "eta", "Shannon limit on Eb/N0 at R/B = eta", |a| {
            format!("{:.3} dB", db(fdt_modulation::min_ebn0(a[0])))
        }),
        (
            "cost231",
            "f_MHz hb hm d_km",
            "COST-231 Hata (medium city, metropolitan)",
            |a| {
                format!(
                    "{:.2} dB, {:.2} dB",
                    fdt_propagation::cost231_loss_db(a[0], a[1], a[2], a[3], false),
                    fdt_propagation::cost231_loss_db(a[0], a[1], a[2], a[3], true)
                )
            },
        ),
        (
            "sirout",
            "N gamma sigma_dB SIR_dB",
            "SIR outage with shadowing (omni, 120, 60)",
            |a| {
                use fdt_cellular::{sir_outage, Antenna::*};
                let n = a[0] as u32;
                format!(
                    "{:.4} / {:.4} / {:.4} (Fenton-Wilkinson)",
                    sir_outage(n, a[1], a[2], a[3], Omni),
                    sir_outage(n, a[1], a[2], a[3], Sector120),
                    sir_outage(n, a[1], a[2], a[3], Sector60)
                )
            },
        ),
        (
            "tcp",
            "MSS_bytes RTT_s loss",
            "TCP throughput with random losses",
            |a| {
                format!(
                    "{:.4e} bit/s",
                    fdt_arq::tcp_throughput_with_loss(a[0] * 8.0, a[1], a[2])
                )
            },
        ),
        (
            "encap",
            "payload header...",
            "encapsulation efficiency, any number of headers (bytes)",
            |a| {
                let total: f64 = a.iter().sum();
                format!(
                    "efficiency {}/{total} = {:.4}, overhead {}",
                    a[0],
                    a[0] / total,
                    total - a[0]
                )
            },
        ),
        ("noise", "T_K B_hz", "thermal noise kTB", |a| {
            format!("{:.2} dBm", fdt_signals::thermal_noise_dbm(a[0], a[1]))
        }),
        ("aloha", "G", "pure and slotted ALOHA throughput", |a| {
            format!(
                "pure S = {:.4}, slotted S = {:.4}",
                fdt_mac::pure_aloha(a[0]),
                fdt_mac::slotted_aloha(a[0])
            )
        }),
        ("csma", "G a", "non-persistent CSMA throughput", |a| {
            format!(
                "S = {:.4} (slotted {:.4})",
                fdt_mac::csma_nonpersistent(a[0], a[1]),
                fdt_mac::csma_nonpersistent_slotted(a[0], a[1])
            )
        }),
        ("arq", "p a W", "S&W, GBN and SR efficiency", |a| {
            let w = a[2] as usize;
            format!(
                "S&W {:.4}  GBN {:.4}  SR {:.4}  (W for continuous tx: {:.0})",
                fdt_arq::efficiency(Protocol::StopAndWait, a[0], a[1]),
                fdt_arq::efficiency(Protocol::GoBackN(w), a[0], a[1]),
                fdt_arq::efficiency(Protocol::SelectiveRepeat(w), a[0], a[1]),
                (1.0 + 2.0 * a[1]).ceil()
            )
        }),
        ("fer", "ber bits", "frame error probability", |a| {
            format!("P = {:.6}", fdt_arq::frame_error_probability(a[0], a[1]))
        }),
        ("bdp", "rate_bps rtt_s", "bandwidth-delay product", |a| {
            let b = fdt_arq::bandwidth_delay_product(a[0], a[1]);
            format!("{b:.0} bit = {:.0} byte", b / 8.0)
        }),
        ("dcf", "n rts(0/1)", "802.11 saturation (Bianchi, FHSS)", |a| {
            let phy = fdt_wlan::Phy::bianchi_fhss();
            let (tau, p) = fdt_wlan::dcf::bianchi_tau_p(a[0] as u32, phy.cw_min, phy.m);
            let s = fdt_wlan::dcf::bianchi_throughput(&phy, a[0] as u32, 8184.0, a[1] != 0.0);
            format!("tau {tau:.4}  p {p:.4}  S {s:.4}")
        }),
        ("fspl", "d_m f_hz", "free-space path loss", |a| {
            format!("L = {:.2} dB", fdt_propagation::free_space_loss_db(a[0], a[1]))
        }),
        (
            "hata",
            "f_MHz hb hm d_km",
            "Okumura-Hata (medium, large city, suburban, open)",
            |a| {
                [Area::MediumCity, Area::LargeCity, Area::Suburban, Area::Open]
                    .map(|ar| {
                        format!(
                            "{ar:?} {:.2} dB",
                            fdt_propagation::hata_loss_db(ar, a[0], a[1], a[2], a[3])
                        )
                    })
                    .join(", ")
            },
        ),
        (
            "hata-range",
            "f_MHz hb hm Lmax",
            "distance of max loss, medium city",
            |a| {
                format!(
                    "d = {:.3} km",
                    fdt_propagation::hata_range_km(Area::MediumCity, a[0], a[1], a[2], a[3])
                )
            },
        ),
        ("margin", "outage sigma_dB", "lognormal fade margin", |a| {
            format!("M = {:.3} dB", fdt_propagation::fade_margin_db(a[0], a[1]))
        }),
        ("outage", "margin_dB sigma_dB", "lognormal outage", |a| {
            format!("P = {:.6}", fdt_propagation::shadowing_outage(a[0], a[1]))
        }),
        ("jakes", "margin_dB sigma n", "fraction of the cell area covered", |a| {
            format!("U = {:.4}", fdt_propagation::cell_area_coverage(a[0], a[1], a[2]))
        }),
        ("reuse", "N gamma", "D/R and SIR (omni, 120, 60 degrees)", |a| {
            use fdt_cellular::{reuse_ratio, sir_db, Antenna::*};
            let n = a[0] as u32;
            format!(
                "q = {:.3}; SIR {:.2} / {:.2} / {:.2} dB",
                reuse_ratio(n),
                sir_db(n, a[1], Omni),
                sir_db(n, a[1], Sector120),
                sir_db(n, a[1], Sector60)
            )
        }),
        (
            "cluster",
            "SIR_dB gamma",
            "smallest cluster (omni, 120, 60 degrees)",
            |a| {
                use fdt_cellular::{min_cluster, Antenna::*};
                format!(
                    "N = {} / {} / {}",
                    min_cluster(a[0], a[1], Omni),
                    min_cluster(a[0], a[1], Sector120),
                    min_cluster(a[0], a[1], Sector60)
                )
            },
        ),
        (
            "ber",
            "EbN0_dB",
            "BER: on-off, BPSK/QPSK, 8-PSK, 16-QAM, 64-QAM, FSK",
            |a| {
                let g = from_db(a[0]);
                format!(
                    "{:.3e}, {:.3e}, {:.3e}, {:.3e}, {:.3e}, {:.3e}",
                    fdt_modulation::ber_orthogonal(g),
                    fdt_modulation::ber_antipodal(g),
                    fdt_modulation::ber_psk(8, g),
                    fdt_modulation::ber_qam(16, g),
                    fdt_modulation::ber_qam(64, g),
                    fdt_modulation::ber_fsk_noncoherent(g)
                )
            },
        ),
        ("q", "x", "Gaussian tail Q(x)", |a| {
            format!("Q = {:.6e}", fdt_math::q(a[0]))
        }),
        ("qinv", "p", "x such that Q(x) = p", |a| {
            format!("x = {:.6}", fdt_math::q_inv(a[0]))
        }),
        ("erfc", "x", "complementary error function", |a| {
            format!("{:.6e}", fdt_math::erfc(a[0]))
        }),
        ("db", "x", "linear -> dB", |a| format!("{:.4} dB", db(a[0]))),
        ("lin", "x_dB", "dB -> linear", |a| format!("{:.6}", from_db(a[0]))),
    ]
}

fn usage(cmds: &[Cmd]) -> String {
    let mut s = String::from("usage: fdt-calc <command> <numbers...>\n\n");
    for (name, args, help, _) in cmds {
        s += &format!("  {name:11} {args:19} {help}\n");
    }
    s
}

fn run(args: &[String]) -> Result<String, String> {
    let cmds = commands();
    let Some(name) = args.first() else {
        return Err(usage(&cmds));
    };
    let Some((_, params, _, f)) = cmds.iter().find(|c| c.0 == name) else {
        return Err(usage(&cmds));
    };
    let nums: Vec<f64> = args[1..]
        .iter()
        .map(|s| s.parse().map_err(|_| format!("not a number: {s}")))
        .collect::<Result<_, _>>()?;
    let wanted = params.split_whitespace().count();
    // A parameter list ending in "..." takes any number of values from `wanted` up.
    let variadic = params.ends_with("...");
    if nums.len() != wanted && !(variadic && nums.len() > wanted) {
        let least = if variadic { "at least " } else { "" };
        return Err(format!("{name} needs {least}{wanted} numbers: {name} {params}"));
    }
    Ok(f(&nums))
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(&args) {
        Ok(out) => println!("{out}"),
        Err(e) => {
            eprintln!("{e}");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call(s: &str) -> Result<String, String> {
        run(&s.split_whitespace().map(String::from).collect::<Vec<_>>())
    }

    #[test]
    fn commands_parse_and_answer() {
        assert_eq!(call("erlang-b 10 10").unwrap(), "B = 0.214582");
        assert_eq!(call("circuits 10 0.02").unwrap(), "N = 17");
        assert_eq!(call("cluster 18 4").unwrap(), "N = 7 / 4 / 3");
        assert!(call("erlang-b 10").unwrap_err().contains("needs 2"));
        assert!(call("erlang-b 10 x").unwrap_err().contains("not a number"));
        assert!(call("nope").unwrap_err().starts_with("usage"));
        // TCP + IP + Ethernet (header, FCS, preamble, gap) around 1460 bytes.
        assert_eq!(
            call("encap 1460 20 20 14 4 8 12").unwrap(),
            "efficiency 1460/1538 = 0.9493, overhead 78"
        );
        assert!(call("encap 1460").unwrap_err().contains("at least 2"));
    }

    #[test]
    fn every_command_runs_on_plausible_input() {
        for (name, params, _, _) in commands() {
            let n = params.split_whitespace().count();
            let args = ["0.1", "5", "2", "1"][..n].join(" ");
            let args = match name {
                "dcf" => "5 0".into(),
                "hata" => "900 30 1.5 2".into(),
                "cost231" => "1800 30 1.5 2".into(),
                "mm1k" => "0.8 1 5".into(),
                "mg1" => "0.8 1 1".into(),
                "overflow" => "10 10 4".into(),
                "sirout" => "7 4 8 18".into(),
                "engset" => "10 3 0.2".into(),
                _ => args,
            };
            assert!(call(&format!("{name} {args}")).is_ok(), "{name}");
        }
    }
}
