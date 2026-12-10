/-
Self-dual crossing identity for bond percolation on small grids.

Checked by the Lean kernel with core Lean only (no Mathlib):

    lean SelfDualCrossing.lean        (toolchain pinned in ./lean-toolchain)

The grid. Take the vertices (x, y) with 0 <= x <= n and 0 <= y < n. Its
bonds are the n * n horizontal bonds (x, y)-(x+1, y) and the (n-1) * (n-1)
vertical bonds (x, y)-(x, y+1) in the interior columns 1 <= x <= n-1.
Vertical bonds in the two boundary columns are left out: they cannot change
whether a left-right crossing exists. So there are m = n^2 + (n-1)^2 bonds.
This graph is isomorphic to its planar dual (for a left-right crossing the
dual asks for a top-bottom crossing of the same shape, turned by 90 degrees).

The statement. Let N k be the number of sets of exactly k open bonds that
contain a path from the left column (x = 0) to the right column (x = n).
Then, for every k,

    N k + N (m - k) = C(m, k).

That is the coefficient form of P(p) + P(1 - p) = 1, where
P(p) = sum_k N k p^k (1 - p)^(m - k) is the probability of a left-right
crossing when each bond is open with probability p. In particular exactly
half of all 2^m bond configurations cross, so P(1/2) = 1/2.

What is proved here: the identity for n = 2 (m = 5, the Wheatstone bridge,
32 configurations) and n = 3 (m = 13, 8192 configurations), by exhaustive
evaluation in the kernel (`decide +kernel`, which does not trust the
compiler, unlike `native_decide`). What is not proved here: the identity for
every n, which needs planar duality. The Rust crate `statmech`
(`selfdual.rs`) enumerates the same grids with a different algorithm
(union-find) and gets the same counts; it also checks n = 4 (2^25
configurations, 4 s), which is too large for the kernel.

Cost: about 50 to 80 s and 3.5 GB of memory (the kernel caches every
intermediate value of the 8192 evaluations), with Lean 4.15.0.

Encoding. A set of vertices is a bit mask: vertex (x, y) is bit y * (n+1) + x.
The open horizontal bonds are the mask H, with bit v set when the bond from
vertex v to vertex v + 1 is open; V is the same for the bond from v to
v + (n+1). One step of growing the cluster from the left column is a few
shifts, ands and ors, which the kernel evaluates on binary numbers.
-/

/-- Binomial coefficients by Pascal's rule. -/
def choose : Nat -> Nat -> Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

/-- `[0, 1, ..., n-1]`, built without library list functions. -/
def upto : Nat -> List Nat
  | 0 => []
  | n + 1 => upto n ++ [n]

/-- Bit positions of the horizontal bonds, row by row. -/
def hBonds (n : Nat) : List Nat :=
  (upto n).foldr (fun y acc => (upto n).map (fun x => y * (n + 1) + x) ++ acc) []

/-- Bit positions of the vertical bonds in the interior columns. -/
def vBonds (n : Nat) : List Nat :=
  (upto (n - 1)).foldr
    (fun x acc => (upto (n - 1)).map (fun y => y * (n + 1) + (x + 1)) ++ acc) []

/-- The number of bonds, `n^2 + (n-1)^2`. -/
def bonds (n : Nat) : Nat := (hBonds n).length + (vBonds n).length

/-- Spread the low bits of configuration `c` over the positions `ps`:
bit `i` of `c` opens the bond at position `ps[i]`. -/
def scatter : List Nat -> Nat -> Nat
  | [], _ => 0
  | p :: ps, c => (c % 2) <<< p ||| scatter ps (c / 2)

/-- One growth step from the vertex set `r` through the open bonds. -/
def step (w h v r : Nat) : Nat :=
  r ||| ((r &&& h) <<< 1) ||| ((r >>> 1) &&& h) ||| ((r &&& v) <<< w) ||| ((r >>> w) &&& v)

/-- Grow until nothing changes, for at most `k` steps. -/
def grow (w h v : Nat) : Nat -> Nat -> Nat
  | 0, r => r
  | k + 1, r =>
    let r' := step w h v r
    if r' = r then r else grow w h v k r'

/-- The vertices of column `x`, as a mask. -/
def column (n x : Nat) : Nat :=
  (upto n).foldr (fun y acc => acc ||| 1 <<< (y * (n + 1) + x)) 0

/-- Does configuration `c` (bit `i` opens bond `i`: horizontal bonds first,
then vertical) contain an open path from the left column to the right one?
The cluster stops growing within (number of vertices) steps. -/
def crosses (n c : Nat) : Bool :=
  let h := scatter (hBonds n) c
  let v := scatter (vBonds n) (c >>> (hBonds n).length)
  let w := n + 1
  let reach := grow w h v (w * n) (column n 0)
  reach &&& column n n != 0

/-- Number of one bits. -/
def popcount : Nat -> Nat -> Nat
  | 0, _ => 0
  | k + 1, c => c % 2 + popcount k (c / 2)

/-- Width of one packed count. Every count here is below 2^13. -/
def slot : Nat := 16

/-- The crossing counts of the configurations `c0, ..., c0 + 2^j - 1`,
packed into one number: `N k` is the digit `k` in base `2^slot`. Halving the
range keeps the kernel's recursion depth at `j`. -/
def packed (n m : Nat) : Nat -> Nat -> Nat
  | 0, c0 => if crosses n c0 then 1 <<< (slot * popcount m c0) else 0
  | j + 1, c0 => packed n m j c0 + packed n m j (c0 + 2 ^ j)

/-- The packed counts of all `2^(bonds n)` configurations. -/
def allCounts (n : Nat) : Nat := packed n (bonds n) (bonds n) 0

/-- `N k` for the n x (n+1) grid. -/
def crossCount (n k : Nat) : Nat := (allCounts n >>> (slot * k)) % 2 ^ slot

/-- Number of crossing configurations. -/
def crossTotal (n : Nat) : Nat :=
  (upto (bonds n + 1)).foldr (fun k acc => crossCount n k + acc) 0

-- The grids have the stated number of bonds.
theorem bonds_two : bonds 2 = 5 := by decide
theorem bonds_three : bonds 3 = 13 := by decide

-- The one expensive step: the kernel runs through every configuration once
-- (n = 3: about 25 s and 3.5 GB of memory). The literal is sum_k N k * 2^(16 k).
theorem allCounts_two : allCounts 2 = 1209018055586806126084096 := by decide +kernel

theorem allCounts_three :
    allCounts 3 = 411457749124190919171216320375866319812793992160799411505463296 := by
  decide +kernel

-- The counts themselves. They match the Rust enumeration. For n = 2 they give
-- the textbook reliability polynomial of the Wheatstone bridge,
-- 2 p^2 q^3 + 8 p^3 q^2 + 5 p^4 q + p^5 = 2 p^2 + 2 p^3 - 5 p^4 + 2 p^5.
theorem counts_two : (upto 6).map (crossCount 2) = [0, 0, 2, 8, 5, 1] := by
  show (upto 6).map (fun k => (allCounts 2 >>> (slot * k)) % 2 ^ slot) = _
  rw [allCounts_two]; decide

theorem counts_three :
    (upto 14).map (crossCount 3) =
      [0, 0, 0, 3, 38, 209, 627, 1089, 1078, 677, 283, 78, 13, 1] := by
  show (upto 14).map (fun k => (allCounts 3 >>> (slot * k)) % 2 ^ slot) = _
  rw [allCounts_three]; decide

/-- The self-dual identity on the 2 x 3 grid (the Wheatstone bridge). -/
theorem selfDual_two :
    forall k, k < 6 -> crossCount 2 k + crossCount 2 (5 - k) = choose 5 k := by
  simp only [crossCount, allCounts_two]; decide

/-- The self-dual identity on the 3 x 4 grid. -/
theorem selfDual_three :
    forall k, k < 14 -> crossCount 3 k + crossCount 3 (13 - k) = choose 13 k := by
  simp only [crossCount, allCounts_three]; decide

/-- Exactly half of the 2^5 configurations cross, so P(1/2) = 1/2. -/
theorem half_two : 2 * crossTotal 2 = 2 ^ 5 := by
  simp only [crossTotal, crossCount, allCounts_two, bonds_two]; decide

/-- Exactly half of the 2^13 configurations cross, so P(1/2) = 1/2. -/
theorem half_three : 2 * crossTotal 3 = 2 ^ 13 := by
  simp only [crossTotal, crossCount, allCounts_three, bonds_three]; decide

-- Only the kernel's evaluation is trusted: no `native_decide`, so no
-- `Lean.ofReduceBool`. `propext` and `Quot.sound` are standard Lean axioms
-- used by `simp` and `decide`.
#print axioms selfDual_three
#print axioms half_three
