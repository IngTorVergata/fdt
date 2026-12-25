//! Section 3.1 — error control codes: CRC (error detection), Hamming distance and cyclic block codes with syndrome
//! decoding (Hamming, BCH, Golay) and algebraic BCH decoding, linear codes from a generator matrix, interleaving,
//! Reed–Solomon over GF(2⁸), convolutional codes with hard and soft Viterbi decoding, soft maximum likelihood
//! decoding of short block codes, and the iterative codes: LDPC with belief propagation, turbo codes with BCJR.

pub mod block;
pub mod conv;
pub mod crc;
pub mod ldpc;
pub mod linear;
pub mod rs;
pub mod turbo;

pub use block::{hamming_distance, CyclicCode};
pub use conv::ConvCode;
pub use crc::Crc;
pub use linear::{deinterleave, interleave, LinearCode};
pub use rs::ReedSolomon;
