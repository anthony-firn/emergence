//! Union-find (disjoint sets) for cluster bookkeeping.
//!
//! [`UnionFind`] keeps cluster sizes, the largest cluster and the sum of
//! squared cluster sizes, all updated in O(1) per merge, which is what
//! Newman-Ziff sweeps need. [`WrapUnionFind`] also stores each vertex's
//! displacement to its root, so a bond that closes a loop reveals the loop's
//! winding around the torus (Newman and Ziff, Phys. Rev. E 64, 016706
//! (2001), section III.B).

/// Disjoint sets with union by size and path halving.
#[derive(Clone, Debug)]
pub struct UnionFind {
    parent: Vec<u32>,
    size: Vec<u32>,
    largest: u32,
    sum_sq: u64,
}

impl UnionFind {
    pub fn new(n: usize) -> Self {
        assert!(n < u32::MAX as usize);
        Self { parent: (0..n as u32).collect(), size: vec![1; n], largest: 1.min(n as u32), sum_sq: n as u64 }
    }

    pub fn reset(&mut self) {
        for (i, p) in self.parent.iter_mut().enumerate() {
            *p = i as u32;
        }
        self.size.fill(1);
        self.largest = 1.min(self.parent.len() as u32);
        self.sum_sq = self.parent.len() as u64;
    }

    #[inline]
    pub fn find(&mut self, mut i: u32) -> u32 {
        while self.parent[i as usize] != i {
            let g = self.parent[self.parent[i as usize] as usize];
            self.parent[i as usize] = g;
            i = g;
        }
        i
    }

    /// Merge the clusters of `a` and `b`; returns whether they were apart.
    #[inline]
    pub fn union(&mut self, a: u32, b: u32) -> bool {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra == rb {
            return false;
        }
        let (sa, sb) = (self.size[ra as usize], self.size[rb as usize]);
        let (big, small) = if sa >= sb { (ra, rb) } else { (rb, ra) };
        self.parent[small as usize] = big;
        let s = sa + sb;
        self.size[big as usize] = s;
        self.largest = self.largest.max(s);
        self.sum_sq += 2 * sa as u64 * sb as u64;
        true
    }

    /// Size of the cluster containing `i`.
    pub fn size_of(&mut self, i: u32) -> u32 {
        let r = self.find(i);
        self.size[r as usize]
    }

    /// Size of the largest cluster.
    pub fn largest(&self) -> u32 {
        self.largest
    }

    /// Sum of squared cluster sizes.
    pub fn sum_sq(&self) -> u64 {
        self.sum_sq
    }
}

/// Which torus directions a newly closed loop winds around.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Winding {
    pub x: bool,
    pub y: bool,
}

/// Union-find that also tracks displacements to detect wrapping on a torus.
#[derive(Clone, Debug)]
pub struct WrapUnionFind {
    parent: Vec<u32>,
    size: Vec<u32>,
    /// Unwrapped displacement from a vertex to its parent.
    d: Vec<[i32; 2]>,
    path: Vec<u32>,
}

impl WrapUnionFind {
    pub fn new(n: usize) -> Self {
        assert!(n < u32::MAX as usize);
        Self { parent: (0..n as u32).collect(), size: vec![1; n], d: vec![[0, 0]; n], path: Vec::with_capacity(64) }
    }

    pub fn reset(&mut self) {
        for (i, p) in self.parent.iter_mut().enumerate() {
            *p = i as u32;
        }
        self.size.fill(1);
        self.d.fill([0, 0]);
    }

    /// Root of `i` and the unwrapped displacement from `i` to the root, with
    /// full path compression.
    #[inline]
    pub fn find(&mut self, i: u32) -> (u32, [i32; 2]) {
        self.path.clear();
        let mut r = i;
        while self.parent[r as usize] != r {
            self.path.push(r);
            r = self.parent[r as usize];
        }
        // Walk back from just below the root, accumulating displacements.
        for k in (0..self.path.len()).rev() {
            let v = self.path[k] as usize;
            let p = self.parent[v] as usize;
            if p as u32 != r {
                self.d[v][0] += self.d[p][0];
                self.d[v][1] += self.d[p][1];
            }
            self.parent[v] = r;
        }
        (r, self.d[i as usize])
    }

    /// Occupy the bond from `a` to `b`, where `b = a + e` unwrapped. Returns
    /// the winding of the loop it closes (none if it merges two clusters).
    #[inline]
    pub fn join(&mut self, a: u32, b: u32, e: [i32; 2]) -> Winding {
        let (ra, da) = self.find(a);
        let (rb, db) = self.find(b);
        if ra == rb {
            // Around the loop a -> b -> root -> a the displacements sum to
            // the winding: e + d(b) - d(a).
            let w = [e[0] + db[0] - da[0], e[1] + db[1] - da[1]];
            return Winding { x: w[0] != 0, y: w[1] != 0 };
        }
        let (sa, sb) = (self.size[ra as usize], self.size[rb as usize]);
        if sa >= sb {
            // d(rb) = rb -> ra = -d(b) - e + d(a)
            self.parent[rb as usize] = ra;
            self.d[rb as usize] = [da[0] - e[0] - db[0], da[1] - e[1] - db[1]];
            self.size[ra as usize] = sa + sb;
        } else {
            self.parent[ra as usize] = rb;
            self.d[ra as usize] = [e[0] + db[0] - da[0], e[1] + db[1] - da[1]];
            self.size[rb as usize] = sa + sb;
        }
        Winding::default()
    }
}
