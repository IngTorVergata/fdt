//! Sections 2.3 and 2.4 — IEEE 802.11: the DCF (CSMA/CA, binary exponential backoff, RTS/CTS and the NAV), its
//! saturation throughput with Bianchi's Markov model (and a simulation to check it), the MAC overhead, the
//! performance anomaly, and the MAC header with its four addresses.

pub mod dcf;
pub mod frag;
pub mod header;
pub mod hidden;
pub mod mgmt;
pub mod rate;

pub use dcf::Phy;
pub use header::{Addresses, Header};
