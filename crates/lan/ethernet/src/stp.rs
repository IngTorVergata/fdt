//! The Spanning Tree Protocol (IEEE 802.1D): computed centrally (the outcome the protocol converges to), and run as
//! the distributed protocol, with bridges that only know the BPDUs they receive.

use std::collections::HashMap;

/// A point-to-point link between port `a.1` of bridge `a.0` and port `b.1` of bridge `b.0`, with a path cost.
#[derive(Clone, Copy, Debug)]
pub struct Link {
    pub a: (usize, u16),
    pub b: (usize, u16),
    pub cost: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    /// The port with the best path towards the root (one per non-root bridge).
    Root,
    /// The port that forwards for its segment (the one closest to the root).
    Designated,
    /// Neither: it receives but does not forward, which breaks the loop.
    Blocked,
}

#[derive(Debug)]
pub struct Tree {
    pub root: usize,
    /// Cost of the best path from each bridge to the root (`u32::MAX` if unreachable).
    pub root_cost: Vec<u32>,
    pub roles: HashMap<(usize, u16), Role>,
}

// --8<-- [start:stp]
/// `ids[i]` is the bridge ID of bridge `i` (priority and MAC: lower wins).
pub fn spanning_tree(ids: &[u64], links: &[Link]) -> Tree {
    let n = ids.len();
    // 1. Root election: the lowest bridge ID.
    let root = (0..n).min_by_key(|&i| ids[i]).unwrap();
    // 2. Root path costs: shortest paths from the root (Bellman–Ford, the graphs are small).
    let mut cost = vec![u32::MAX; n];
    cost[root] = 0;
    for _ in 0..n {
        for l in links {
            for (x, y) in [(l.a.0, l.b.0), (l.b.0, l.a.0)] {
                if cost[x] != u32::MAX && cost[x] + l.cost < cost[y] {
                    cost[y] = cost[x] + l.cost;
                }
            }
        }
    }
    // 3. Root port of each other bridge: lowest (path cost, neighbour ID, neighbour port, own port).
    let mut roles = HashMap::new();
    for b in (0..n).filter(|&b| b != root && cost[b] != u32::MAX) {
        let best = links
            .iter()
            .flat_map(|l| [(l.a, l.b, l.cost), (l.b, l.a, l.cost)])
            .filter(|&(me, other, _)| me.0 == b && cost[other.0] != u32::MAX)
            .min_by_key(|&(me, other, c)| (cost[other.0] + c, ids[other.0], other.1, me.1))
            .unwrap();
        roles.insert(best.0, Role::Root);
    }
    // 4. On each link the end with the lowest (root cost, bridge ID, port) is designated; a port that is neither
    //    root nor designated is blocked.
    for l in links {
        let key = |(br, p): (usize, u16)| (cost[br], ids[br], p);
        let (des, other) = if key(l.a) <= key(l.b) { (l.a, l.b) } else { (l.b, l.a) };
        roles.insert(des, Role::Designated);
        roles.entry(other).or_insert(Role::Blocked);
    }
    Tree {
        root,
        root_cost: cost,
        roles,
    }
}
// --8<-- [end:stp]

// --8<-- [start:bpdu]
/// A configuration BPDU: `(root ID, root path cost, sender bridge ID, sender port)`. Tuples compare field by field, so
/// "better" is simply "smaller".
pub type Bpdu = (u64, u32, u64, u16);

/// A port: (bridge index, port number).
type Port = (usize, u16);
/// What a bridge believes: (root ID, root path cost, root port), and its designated ports with their BPDUs.
type View = ((u64, u32, Option<u16>), Vec<(Port, Bpdu)>);

/// The distributed protocol, advanced one hello time (2 s) at a time. Each bridge keeps, for each port, the best BPDU
/// heard there and its age; from that alone it picks its root, root port and designated ports.
pub struct Distributed {
    ids: Vec<u64>,
    links: Vec<Link>,
    /// Ports the bridges see as connected (carrier present).
    up: Vec<bool>,
    /// Links that actually carry frames: a silent failure leaves `up` true and makes this false.
    delivers: Vec<bool>,
    /// Hellos after which stored information expires (max age 20 s = 10 hellos).
    max_age: u32,
    info: HashMap<(usize, u16), (Bpdu, u32)>,
}

impl Distributed {
    pub fn new(ids: &[u64], links: &[Link], max_age: u32) -> Self {
        Distributed {
            ids: ids.to_vec(),
            links: links.to_vec(),
            up: vec![true; links.len()],
            delivers: vec![true; links.len()],
            max_age,
            info: HashMap::new(),
        }
    }

    /// The ports of bridge `b`, each with the far end and the cost of its link (only links that are up).
    fn ports(&self, b: usize) -> Vec<(Port, Port, u32)> {
        self.links
            .iter()
            .zip(&self.up)
            .filter(|(_, &up)| up)
            .flat_map(|(l, _)| [(l.a, l.b, l.cost), (l.b, l.a, l.cost)])
            .filter(|&(me, _, _)| me.0 == b)
            .collect()
    }

    /// What bridge `b` believes: `(root, cost, root port)` and the BPDU it sends on each of its designated ports.
    /// Only BPDUs heard from other bridges count as paths to the root; on a designated port the bridge stores its own.
    fn view(&self, b: usize) -> View {
        let me_id = self.ids[b];
        let own = self.ports(b);
        let best = own
            .iter()
            .filter_map(|&(me, _, c)| {
                self.info
                    .get(&me)
                    .map(|&((r, rc, s, sp), _)| ((r, rc + c, s, sp, me.1), me.1))
            })
            .filter(|&((r, _, s, ..), _)| s != me_id && r < me_id)
            .min();
        let (root, cost, root_port) = match best {
            Some(((r, c, ..), p)) => (r, c, Some(p)),
            None => (me_id, 0, None),
        };
        let designated = own
            .iter()
            .filter(|&&(me, _, _)| Some(me.1) != root_port)
            .map(|&(me, _, _)| (me, (root, cost, me_id, me.1)))
            .filter(|(me, mine)| {
                self.info
                    .get(me)
                    .map_or(true, |(theirs, _)| theirs.2 == me_id || mine < theirs)
            })
            .collect();
        ((root, cost, root_port), designated)
    }

    /// One hello time: stored information ages, then every bridge sends its BPDU on its designated ports (and records
    /// it there). A port records a received BPDU that is better than what it holds, or that comes from the same sender
    /// as the one it holds (fresh news, even if worse).
    pub fn hello(&mut self) {
        let max_age = self.max_age;
        self.info.retain(|_, (_, age)| {
            *age += 1;
            *age <= max_age
        });
        let mut sent = vec![];
        for b in 0..self.ids.len() {
            for (me, bpdu) in self.view(b).1 {
                sent.push((me, bpdu));
                let i = self.links.iter().position(|l| l.a == me || l.b == me).unwrap();
                if self.delivers[i] {
                    let far = if self.links[i].a == me {
                        self.links[i].b
                    } else {
                        self.links[i].a
                    };
                    sent.push((far, bpdu));
                }
            }
        }
        for (port, bpdu) in sent {
            let same_sender = |old: &Bpdu| (old.2, old.3) == (bpdu.2, bpdu.3);
            match self.info.get(&port) {
                Some((old, _)) if bpdu > *old && !same_sender(old) => {}
                _ => {
                    self.info.insert(port, (bpdu, 0));
                }
            }
        }
    }

    /// A link fails. If both ends notice (loss of carrier) they drop what they learned on it at once; a failure they
    /// cannot see (a link that stays up but loses frames in one direction) is noticed only when the BPDUs expire.
    pub fn fail(&mut self, link: usize, detected: bool) {
        self.delivers[link] = false;
        if detected {
            self.up[link] = false;
            let l = self.links[link];
            self.info.remove(&l.a);
            self.info.remove(&l.b);
        }
    }

    /// The tree the bridges currently agree on, in the same form as [`spanning_tree`].
    pub fn tree(&self) -> Tree {
        let n = self.ids.len();
        let mut roles = HashMap::new();
        let mut root_cost = vec![0; n];
        for (b, rc) in root_cost.iter_mut().enumerate() {
            let ((_, cost, root_port), designated) = self.view(b);
            *rc = cost;
            for (me, _, _) in self.ports(b) {
                roles.insert(me, Role::Blocked);
            }
            if let Some(p) = root_port {
                roles.insert((b, p), Role::Root);
            }
            for (me, _) in designated {
                roles.insert(me, Role::Designated);
            }
        }
        // The bridge whose ID is the best root anyone believes in.
        let best = (0..n).map(|b| self.view(b).0 .0).min().unwrap();
        let root = (0..n).find(|&b| self.ids[b] == best).unwrap();
        Tree { root, root_cost, roles }
    }
}

/// Hellos until the distributed protocol gives the working links the same roles as [`spanning_tree`] computed over
/// them (`None` if it has not within `limit`).
pub fn hellos_to_converge(stp: &mut Distributed, limit: u32) -> Option<u32> {
    let live: Vec<Link> = stp
        .links
        .iter()
        .zip(&stp.delivers)
        .filter(|(_, &d)| d)
        .map(|(l, _)| *l)
        .collect();
    let target = spanning_tree(&stp.ids, &live).roles;
    (1..=limit).find(|_| {
        stp.hello();
        let roles = stp.tree().roles;
        target.iter().all(|(port, role)| roles.get(port) == Some(role))
    })
}
// --8<-- [end:bpdu]

#[cfg(test)]
mod tests {
    use super::*;

    fn triangle() -> Vec<Link> {
        vec![
            Link {
                a: (0, 1),
                b: (1, 1),
                cost: 19,
            },
            Link {
                a: (0, 2),
                b: (2, 1),
                cost: 19,
            },
            Link {
                a: (1, 2),
                b: (2, 2),
                cost: 19,
            },
        ]
    }

    #[test]
    fn a_triangle_blocks_exactly_one_port() {
        let t = spanning_tree(&[10, 20, 30], &triangle());
        assert_eq!(t.root, 0);
        assert_eq!(t.root_cost, vec![0, 19, 19]);
        assert_eq!(t.roles[&(1, 1)], Role::Root);
        assert_eq!(t.roles[&(2, 1)], Role::Root);
        // On the 1–2 link both are 19 from the root: bridge 1 has the lower ID, so bridge 2's port is blocked.
        assert_eq!(t.roles[&(1, 2)], Role::Designated);
        assert_eq!(t.roles[&(2, 2)], Role::Blocked);
        assert_eq!(t.roles.values().filter(|&&r| r == Role::Blocked).count(), 1);
    }

    #[test]
    fn a_failure_unblocks_the_backup_link() {
        let mut links = triangle();
        links.remove(1); // the 0–2 link fails
        let t = spanning_tree(&[10, 20, 30], &links);
        assert_eq!(t.root_cost[2], 38);
        assert_eq!(t.roles[&(2, 2)], Role::Root);
        assert!(t.roles.values().all(|&r| r != Role::Blocked));
    }

    #[test]
    fn distributed_protocol_agrees_with_the_central_computation() {
        // A ring of five bridges plus a chord: the protocol must find the same tree using only BPDUs.
        let ids = [50, 20, 40, 10, 30];
        let l = |a: (usize, u16), b: (usize, u16), cost| Link { a, b, cost };
        let links = [
            l((0, 1), (1, 1), 19),
            l((1, 2), (2, 1), 19),
            l((2, 2), (3, 1), 19),
            l((3, 2), (4, 1), 19),
            l((4, 2), (0, 2), 19),
            l((1, 3), (4, 3), 4),
        ];
        let mut stp = Distributed::new(&ids, &links, 10);
        let first = hellos_to_converge(&mut stp, 50).unwrap();
        assert!(first <= 5, "{first}");
        assert_eq!(stp.tree().root, 3);
        // A failure both ends see: the backup path takes over within a few hellos.
        let mut seen = Distributed::new(&ids, &links, 10);
        hellos_to_converge(&mut seen, 50);
        seen.fail(2, true);
        assert!(hellos_to_converge(&mut seen, 50).unwrap() <= 5);
        // A silent failure: the stale information must first expire (max age = 10 hellos).
        stp.fail(2, false);
        let silent = hellos_to_converge(&mut stp, 50).unwrap();
        assert!(silent > 10, "{silent}");
    }

    #[test]
    fn a_cheaper_path_wins_over_a_direct_one() {
        // 0–2 directly costs 100; through 1 it costs 4 + 4.
        let links = [
            Link {
                a: (0, 1),
                b: (1, 1),
                cost: 4,
            },
            Link {
                a: (1, 2),
                b: (2, 1),
                cost: 4,
            },
            Link {
                a: (0, 2),
                b: (2, 2),
                cost: 100,
            },
        ];
        let t = spanning_tree(&[1, 2, 3], &links);
        assert_eq!(t.root_cost[2], 8);
        assert_eq!((t.roles[&(2, 1)], t.roles[&(2, 2)]), (Role::Root, Role::Blocked));
    }
}
