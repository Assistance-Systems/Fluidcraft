bash <<'FC_SETUP_21'
# SPDX-License-Identifier: AGPL-3.0-or-later
set -euo pipefail
export LC_ALL=C
umask 077
gpu='f8837f8003e7c901d560267229a89f1bc1460303'
mesh='61ec5bbf462678e779c7761ffc6338fd5178911c'
ancestor='4b3ad450a1b1ca7aa73ff3af0a05ce6bb9f1c5b3'
url='https://github.com/Assistance-Systems/Fluidcraft.git'
root=$(mktemp -d /tmp/fluidcraft-pressure2.XXXXXXXX)
printf 'Temporary workspace: %s\n' "$root"
cd "$root"
if [[ $EUID == 0 || ! -e /dev/dxg ]]; then echo "Use a non-root WSL GPU session" >&2; exit 1; fi
for cmd in cargo git python3 flock rustc; do command -v "$cmd" >/dev/null; done
git init -q run
cd run
if ! git fetch -q --no-tags --depth=1 "$url" "$ancestor" "$mesh" "$gpu"; then
    git fetch -q --no-tags --depth=64 "$url" main codex/fv-solver-performance-4b3ad45
fi
for ref in "$ancestor" "$mesh" "$gpu"; do git cat-file -e "$ref^{commit}"; done
git -c advice.detachedHead=false checkout -q --detach "$mesh"
test "$(git rev-parse HEAD)" = "$mesh"
git diff --full-index --binary "$ancestor" "$gpu" -- . ':!fv/src/gpu/simple.rs' | git apply --3way --index
python3 - "$ancestor" "$gpu" <<'FC_JOIN'
import pathlib, subprocess, sys
path = pathlib.Path('fv/src/gpu/simple.rs')
def source(ref):
    return subprocess.check_output(['git', 'show', ref + ':' + str(path)]).decode()
before, branch = map(source, sys.argv[1:])
current = path.read_text()
a = '            non_orth_correctors: st.non_orth_correctors,'
b = '\n'.join(current.splitlines()[694:696])
if 's.m.orthogonal' not in b or before.replace(a,b) != current or branch.count(a) != 1 or 'quality_revision,\n'+a not in branch:
    raise SystemExit('Unexpected SIMPLE versions')
path.write_text(branch.replace(a,b))
FC_JOIN
git add -- fv/src/gpu/simple.rs
printf 'PR81=%s solver=%s\n' "$mesh" "$gpu"
sed 's/^$/ /' > "$root/solver.patch" <<'FC_DIFF_solver'
diff --git a/fv/src/gpu/work.rs b/fv/src/gpu/work.rs
--- a/fv/src/gpu/work.rs
+++ b/fv/src/gpu/work.rs
@@ -129,7 +129,10 @@
 #[derive(Clone, Copy, Debug, Default)]
 pub(super) struct DispatchOptions {
     pub trim_blocks: bool,
-    pub group_colours: bool,
+    pub group_colours: bool,
+    pub fuse_down_cheb: bool,
+    pub initialize_pressure: bool,
+    pub reuse_pressure_matrix: bool,
 }

 pub struct Work {
@@ -467,7 +470,17 @@
             ],
         })
     }
-
+
+    // Keep the level, row count, inverse diagonal and Chebyshev coefficient of
+    // the first operation. Its RHS and x2 now come from a single mixed kernel.
+    pub(super) fn fuse_down_cheb(&self, w32: &Work, op: &mut Op, x2: &wgpu::Buffer) {
+        debug_assert_eq!((op.kernel(), op.level(), op.aux), ("a_cheb_zero", Some(0), 0));
+        debug_assert_eq!(op.items(), self.n);
+        op.bg0 = w32.bind_with(Some(&self.r), Some(&self.sc), Some(&w32.r), x2, &op._params);
+        op.kernel = "m_down_cheb";
+        op.pipe = self.kernels.pipe(op.kernel);
+    }
+
     /// An op of kernel `kernel` on `u`, `v` (read) and `w` (write), unused ones `None`.
     #[allow(clippy::too_many_arguments)]
     pub fn op(&self, kernel: &'static str, u: Option<&wgpu::Buffer>, v: Option<&wgpu::Buffer>, w: Option<&wgpu::Buffer>, p: Params, groups: (u32, u32), mat: Option<usize>) -> Op {
diff --git a/fv/src/gpu/amg.rs b/fv/src/gpu/amg.rs
--- a/fv/src/gpu/amg.rs
+++ b/fv/src/gpu/amg.rs
@@ -162,7 +162,7 @@
     /// The Chebyshev smoother's second solution vector and direction vector, and the group 1 of the fused
     /// prolongation and first step (single chunk): made by [`Work::ensure_poly`] for the levels above the fused
     /// part, when a solve asks for that smoother.
-    x2: Option<wgpu::Buffer>,
+    pub(super) x2: Option<wgpu::Buffer>,
     d: Option<wgpu::Buffer>,
     jprolong: Option<wgpu::BindGroup>,
 }
diff --git a/fv/src/gpu/kernels.rs b/fv/src/gpu/kernels.rs
--- a/fv/src/gpu/kernels.rs
+++ b/fv/src/gpu/kernels.rs
@@ -248,7 +248,9 @@
         pipes
             .entry(name)
             .or_insert_with(|| {
-                let (layout, module) = if mixed {
+                let (layout, module) = if name == "m_down_cheb" {
+                    (&self.amg_layouts().pl, self.mixed_module())
+                } else if mixed {
                     (&self.pl_vec, self.mixed_module())
                 } else if fused {
                     let l = self.fuse_layouts();
diff --git a/fv/src/gpu/mixed.wgsl b/fv/src/gpu/mixed.wgsl
--- a/fv/src/gpu/mixed.wgsl
+++ b/fv/src/gpu/mixed.wgsl
@@ -62,7 +62,27 @@
     if (i >= p.n || stopped()) { return; }
     w32s[i] = f32(u64s[i] / scale());
 }
-
+
+// For this entry point the f64 scalars are read-only at binding 1.
+// The f32 side receives its active flag, RHS and first Chebyshev iterate.
+// Keep the conversion to f32 before both multiplications, as in a_cheb_zero.
+@group(0) @binding(3) var<storage, read_write> cycle_sc: array<f32>;
+@group(0) @binding(4) var<storage, read_write> cheb_x2: array<f32>;
+@group(1) @binding(3) var<storage, read> cycle_ei: array<f32>;
+
+@compute @workgroup_size(256)
+fn m_down_cheb(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
+    let i = gid(g, nw);
+    let active_flag = v64s[ACTIVE];
+    if (i == 0u) { cycle_sc[ACTIVE] = f32(active_flag); }
+    if (i >= p.n || active_flag == 0.0) { return; }
+    let raw = v64s[RAW];
+    let norm = select(1.0, raw, raw > 1e-290 && raw < 1e290);
+    let rhs = f32(u64s[i] / norm);
+    w32s[i] = rhs;
+    cheb_x2[i] = bitcast<f32>(p.b1) * (rhs * cycle_ei[2u * i + 1u]);
+}
+
 // The correction back: w64 = f64(u32) * scale.
 @compute @workgroup_size(256)
 fn m_up(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
diff --git a/fv/src/gpu/amgmixed.rs b/fv/src/gpu/amgmixed.rs
--- a/fv/src/gpu/amgmixed.rs
+++ b/fv/src/gpu/amgmixed.rs
@@ -160,9 +160,21 @@
         // `AmgSettings::fuse_convert`: the conversion up is part of the kernel of the flexible CG's dot products (krylov.rs)
         let fused = st.fuse_convert && self.fuse.krylov;
         self.build_pcg_with_cycle(None, true, fused.then_some(&w32.x), &|z| {
-            let down = self.op_with_part("m_down_r", Some(&self.r), None, Some(&w32.r), &w32.sc, Params { n, guard: 1, ..Default::default() }, self.dims);
-            let mut ops = vec![down];
-            ops.extend(w32.amg_cycle_ops(g, &w32.x, st, dense));
+            let mut ops = w32.amg_cycle_ops(g, &w32.x, st, dense);
+            // A fully fused hierarchy, a direct solve and Gauss-Seidel do not
+            // start with cheb_zero. Higher degrees also need a direction vector.
+            let combine = self.dispatch_options.fuse_down_cheb
+                && matches!(st.smoother, amg::Smoother::Chebyshev { degree: 1, .. })
+                && ops.first().is_some_and(|op| {
+                    op.kernel() == "a_cheb_zero" && op.level() == Some(0) && op.aux == 0 && op.items() == self.n
+                });
+            if combine {
+                let x2 = g.levels[0].x2.as_ref().expect("first polynomial iterate");
+                self.fuse_down_cheb(w32, &mut ops[0], x2);
+            } else {
+                let down = self.op_with_part("m_down_r", Some(&self.r), None, Some(&w32.r), &w32.sc, Params { n, guard: 1, ..Default::default() }, self.dims);
+                ops.insert(0, down);
+            }
             if !fused {
                 ops.push(self.op("m_up", Some(&w32.x), None, Some(z), Params { n, guard: 1, ..Default::default() }, self.dims, None));
             }
diff --git a/fv/src/gpu/prof.rs b/fv/src/gpu/prof.rs
--- a/fv/src/gpu/prof.rs
+++ b/fv/src/gpu/prof.rs
@@ -114,7 +114,7 @@
 impl AmgProfile {
     /// The rows that belong to the cycle (the kernels of the hierarchy), not the CG's.
     pub fn cycle_rows(&self) -> impl Iterator<Item = &KernelRow> {
-        self.rows.iter().filter(|r| r.kernel.starts_with("a_") || r.kernel.starts_with("c_"))
+        self.rows.iter().filter(|r| r.kernel.starts_with("a_") || r.kernel.starts_with("c_") || r.kernel == "m_down_cheb")
     }
 }

@@ -320,7 +320,8 @@
         // face and cell of the entry and the coefficient
         ("k_spmv", _) => n_items * (4 + 3 * cg) + 2 * ni * (8 + cg),
         ("k_spmv_dot", _) => n_items * (4 + 4 * cg) + 2 * ni * (8 + cg),
-        ("m_down_r", _) => n_items * (8 + 4),
+        ("m_down_r", _) => n_items * (8 + 4),
+        ("m_down_cheb", _) => n_items * (8 + 4 + 4 + 4),
         ("m_up", _) => n_items * (4 + 8),
         // the correction up and the flexible CG's two dot products: the 32-bit correction, the residual, the old z read, the new z written
         ("m_up_dot2", _) => n_items * (4 + 8 + 8 + 8),
diff --git a/fv/src/gpu/fvops.rs b/fv/src/gpu/fvops.rs
--- a/fv/src/gpu/fvops.rs
+++ b/fv/src/gpu/fvops.rs
@@ -936,7 +936,16 @@
     /// Add `-∇·(Γ ∇φ)` to `a` ([`ops::laplacian`](crate::ops::laplacian)): `gamma` per face; with a
     /// cell gradient `grad` the explicit non-orthogonal correction (limited on a poor mesh).
     pub fn laplacian(&self, plan: &mut Plan, a: &DeviceMatrix, gamma: &GpuArray, phi: &GpuField, grad: Option<&GpuArray>) -> Result<(), String> {
-        self.expect_matrix(a)?;
+        self.laplacian_term(plan, a, gamma, phi, grad, None)
+    }
+
+    // Some(div) is reserved for the first and only Laplacian in pressure assembly.
+    // Every internal face and cell is overwritten; the public laplacian still adds.
+    pub(super) fn laplacian_term(
+        &self, plan: &mut Plan, a: &DeviceMatrix, gamma: &GpuArray, phi: &GpuField,
+        grad: Option<&GpuArray>, pressure_div: Option<&GpuArray>,
+    ) -> Result<(), String> {
+        self.expect_matrix(a)?;
         self.expect_field(phi)?;
         self.expect("gamma", gamma, self.n_faces(), 1)?;
         if let Some(g) = grad {
@@ -944,7 +953,7 @@
         }
         let s = self.scratch()?;
         let g = grad.map(|g| &g.buf).unwrap_or(&self.dummy);
-        let flags = [grad.is_some() as u32, self.geom.poor as u32];
+        let flags = [grad.is_some() as u32, self.geom.poor as u32, pressure_div.is_some() as u32];
         let int = self.op(
             "k_lap_int",
             &[Own, Nbr, Sf, Dlt, Wt],
@@ -963,7 +972,17 @@
             self.n_boundary(),
         );
         self.push(plan, bnd)?;
-        self.gather(plan, a)
+        if let Some(div) = pressure_div {
+            self.expect("pressure divergence", div, self.n_cells(), 1)?;
+            let op = self.op(
+                "k_pressure_gather", &[Own, Cst, Cfc],
+                &[(Ia, &s.fa.buf), (Ib, &s.fb.buf), (Ic, &s.fs.buf), (Id, &div.buf),
+                  (Oa, &a.diag.buf), (Ob, &a.source.buf)], &[], &[], self.n_cells(),
+            );
+            self.push(plan, op)
+        } else {
+            self.gather(plan, a)
+        }
     }

     /// The face fluxes `Γ ∇φ·S_f` that [`FvDevice::laplacian`] uses, for the current `phi`, positive
@@ -1195,7 +1214,33 @@
         if self.work.is_some() || !self.lanes.is_empty() {
             return Err("choose GPU dispatch options before the first linear solve".into());
         }
-        self.dispatch_options = DispatchOptions { trim_blocks, group_colours };
+        self.dispatch_options.trim_blocks = trim_blocks;
+        self.dispatch_options.group_colours = group_colours;
+        Ok(())
+    }
+
+    /// Configure before building SIMPLE. These change neither precision nor solver tolerances.
+    /// Matrix retention only applies to already eligible non-orthogonal AMG correctors.
+    pub fn set_pressure_work(&mut self, initialize: bool, retain_matrix: bool) -> Result<(), String> {
+        if self.work.is_some() || !self.lanes.is_empty() {
+            return Err("choose pressure work before the first linear solve".into());
+        }
+        self.dispatch_options.initialize_pressure = initialize;
+        self.dispatch_options.reuse_pressure_matrix = retain_matrix;
+        Ok(())
+    }
+
+    pub(super) fn initializes_pressure(&self) -> bool {
+        self.dispatch_options.initialize_pressure
+    }
+
+    /// Combine mixed residual conversion with the finest degree-one Chebyshev
+    /// step. Select before creating workspaces; programs are cached per device.
+    pub fn set_mixed_cheb_fusion(&mut self, enabled: bool) -> Result<(), String> {
+        if self.work.is_some() || !self.lanes.is_empty() {
+            return Err("choose mixed Chebyshev fusion before the first linear solve".into());
+        }
+        self.dispatch_options.fuse_down_cheb = enabled;
         Ok(())
     }

@@ -1324,7 +1369,9 @@
                 progs.push(w.take_prog(j.method));
             }
             let run = {
-                let js: Vec<Job> = jobs.iter().zip(&progs).map(|(j, p)| Job { prog: p, c: j.c, mean: None, load: Some((j.a, j.x)), store: Some(j.x) }).collect();
+                let js: Vec<Job> = jobs.iter().zip(&progs).map(|(j, p)| Job {
+                    prog: p, c: j.c, mean: None, load: Some(super::krylov::DeviceLoad::All(j.a, j.x)), store: Some(j.x),
+                }).collect();
                 run_jobs(&mut lanes, &js, &ar)
             };
             for ((w, j), p) in lanes.iter_mut().zip(jobs).zip(progs) {
diff --git a/fv/src/solver.rs b/fv/src/solver.rs
--- a/fv/src/solver.rs
+++ b/fv/src/solver.rs
@@ -611,7 +611,22 @@
         let dev = self.gpu.parked.as_mut().ok_or("select GPU dispatch options immediately after use_gpu")?;
         dev.set_dispatch_options(trim_blocks, group_colours)
     }
-
+
+    /// Optional GPU-only fusion for degree-one mixed Chebyshev cycles.
+    #[cfg(feature = "gpu")]
+    pub fn set_gpu_mixed_cheb_fusion(&mut self, enabled: bool) -> Result<(), String> {
+        let dev = self.gpu.parked.as_mut().ok_or("select mixed Chebyshev fusion immediately after use_gpu")?;
+        dev.set_mixed_cheb_fusion(enabled)
+    }
+
+    /// Opt into single-pass pressure initialization and/or retaining the LDU coefficients
+    /// across successful correctors. Select after use_gpu, before the first iteration.
+    #[cfg(feature = "gpu")]
+    pub fn set_gpu_pressure_work(&mut self, initialize: bool, retain_matrix: bool) -> Result<(), String> {
+        let dev = self.gpu.parked.as_mut().ok_or("select pressure work immediately after use_gpu")?;
+        dev.set_pressure_work(initialize, retain_matrix)
+    }
+
     /// Choose the GPU pressure preconditioner after use_gpu, before the first
     /// step. The pressure matrix, CG solution and stopping test remain f64.
     /// Reuse applies only to successive non-orthogonal correctors.
diff --git a/fv/tests/gpu_smoother.rs b/fv/tests/gpu_smoother.rs
--- a/fv/tests/gpu_smoother.rs
+++ b/fv/tests/gpu_smoother.rs
@@ -420,7 +420,44 @@
     let (r0, r1) = (run(&ctx, &m, &a, settings(Cycle::V, Smoother::GaussSeidel), false, None), run(&ctx, &m, &a, s, false, None));
     assert_eq!((r0.info.iterations, r0.dispatches), (r1.info.iterations, r1.dispatches));
 }
-
+
+/// Compare identical hierarchies. No coarse fusion in the first pair, so
+/// the first cycle operation must be a finest-level polynomial step.
+#[test]
+fn mixed_down_cheb_equivalence() {
+    let Some(ctx) = device() else { return };
+    if let Ok(expected) = std::env::var("FC_GRID_DEVICE") {
+        assert_eq!(ctx.adapter_name, expected);
+    }
+    let (_, m, a) = cases().into_iter().find(|(n, _, _)| n.starts_with("4:1")).unwrap();
+    for (cycle, sm, rows, saved) in [
+        (Cycle::V, Smoother::chebyshev(1), 0, 1usize),
+        (Cycle::W, Smoother::chebyshev(1), gpu::DEFAULT_FUSE_ROWS, 1),
+        (Cycle::V, Smoother::chebyshev(2), 0, 0),
+        (Cycle::V, Smoother::GaussSeidel, 0, 0),
+    ] {
+        let opts = AmgSettings { fuse_convert: true, ..settings(cycle, sm) };
+        let f = Fuse { krylov: true, coarse_rows: rows };
+        let baseline = run(&ctx, &m, &a, opts, true, Some(f));
+        let mut dev = dev_for(&ctx, &m);
+        dev.set_mixed_cheb_fusion(true).unwrap();
+        dev.set_dispatch_options(false, false).unwrap();
+        dev.set_fuse(f);
+        let candidate = solve_on(&mut dev, &m, &a, opts, true);
+        assert!(dev.set_mixed_cheb_fusion(false).is_err());
+        assert!(baseline.info.converged && candidate.info.converged);
+        assert_eq!(baseline.dispatches, candidate.dispatches + saved);
+        assert_eq!(baseline.info.iterations, candidate.info.iterations);
+        assert_eq!(baseline.info.final_residual.to_bits(), candidate.info.final_residual.to_bits());
+        assert_eq!(baseline.x.len(), candidate.x.len());
+        for (i, (x, y)) in baseline.x.iter().zip(&candidate.x).enumerate() {
+            assert!(x.is_finite() && y.is_finite());
+            assert_eq!(x.to_bits(), y.to_bits(), "pressure differs at row {i}");
+        }
+        println!("fusion_ok {cycle:?} {sm:?} rows={rows} saved={saved} iter={}", candidate.info.iterations);
+    }
+}
+
 /// Not a check: the iterations of the polynomial smoother against the ratio of its interval (`cargo test ... -- --ignored
 /// --nocapture`), the table the default ratio was taken from. Degree 1 is damped Jacobi with `1 / (1 + 1 / ratio)`; the
 /// l1-Jacobi smoother of a matrix with zero row sums (the excess of a row `D - sum |a_ij|` is zero: Neumann pressure
diff --git a/fv/src/gpu/fv.wgsl b/fv/src/gpu/fv.wgsl
--- a/fv/src/gpu/fv.wgsl
+++ b/fv/src/gpu/fv.wgsl
@@ -527,8 +527,14 @@
         let gf = V(w * gp.x + (real(1) - w) * gn.x, w * gp.y + (real(1) - w) * gn.y, w * gp.z + (real(1) - w) * gn.z);
         corr = limited(id[f] * dotv(k, gf), coef * (ia[q] - ia[po]), p.i1 != 0u);
     }
-    oa[f] = oa[f] - coef;
-    ob[f] = ob[f] - coef;
+    // A standalone pressure equation has no preceding terms to accumulate.
+    if (p.i2 != 0u) {
+        oa[f] = real(0) - coef;
+        ob[f] = real(0) - coef;
+    } else {
+        oa[f] = oa[f] - coef;
+        ob[f] = ob[f] - coef;
+    }
     oc[f] = coef;
     od[f] = coef;
     oe[f] = corr;
@@ -829,24 +835,41 @@

 // add every cell's shares of its faces to its diagonal and source.
 // ia owner diagonal share, ib neighbour diagonal share, ic owner source share; oa diag, ob source.
-@compute @workgroup_size(256)
-fn k_gather(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
-    let c = gid(g, nw);
-    if (c >= p.n) { return; }
-    var d = real(0);
-    var s = real(0);
-    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
-        let f = cfc[k];
-        if (own[f] == c) {
-            d = d + ia[f];
-            s = s + ic[f];
-        } else if (f < p.ni) {
-            d = d + ib[f];
-            s = s - ic[f];
-        }
-    }
-    oa[c] = oa[c] + d;
-    ob[c] = ob[c] + s;
+struct FvGathered { diag: real, rhs: real }
+fn fv_gather_row(c: u32) -> FvGathered {
+    var d = real(0);
+    var s = real(0);
+    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
+        let f = cfc[k];
+        if (own[f] == c) {
+            d = d + ia[f];
+            s = s + ic[f];
+        } else if (f < p.ni) {
+            d = d + ib[f];
+            s = s - ic[f];
+        }
+    }
+    return FvGathered(d, s);
+}
+
+@compute @workgroup_size(256)
+fn k_gather(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
+    let c = gid(g, nw);
+    if (c >= p.n) { return; }
+    let row = fv_gather_row(c);
+    oa[c] = oa[c] + row.diag;
+    ob[c] = ob[c] + row.rhs;
+}
+
+// Initialize (diag, source) and subtract div(HbyA). Preserve the order of
+// zero + gather, then k_sub. Pinning, if needed, runs afterwards.
+@compute @workgroup_size(256)
+fn k_pressure_gather(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
+    let c = gid(g, nw);
+    if (c >= p.n) { return; }
+    let row = fv_gather_row(c);
+    oa[c] = real(0) + row.diag;
+    ob[c] = (real(0) + row.rhs) - id[c];
 }

 // The source of the plain matrix of a transport equation: upwind convection and diffusion without the non-orthogonal part
diff --git a/fv/src/gpu/simple.rs b/fv/src/gpu/simple.rs
--- a/fv/src/gpu/simple.rs
+++ b/fv/src/gpu/simple.rs
@@ -660,9 +660,13 @@
         {
             let plan = &mut pressure_matrix;
             dev.grad_least_squares(plan, &p, &gpk)?;
-            dev.zero_matrix(plan, &ap);
-            dev.laplacian(plan, &ap, &r_at_f, &p, Some(&gpk))?;
-            step(plan, dev.op("k_sub", &[], &[(Ia, &div_hbya.buf), (Oa, &ap.source.buf)], &[], &[], n))?;
+            if gas.is_none() && dev.initializes_pressure() {
+                dev.laplacian_term(plan, &ap, &r_at_f, &p, Some(&gpk), Some(&div_hbya))?;
+            } else {
+                dev.zero_matrix(plan, &ap);
+                dev.laplacian(plan, &ap, &r_at_f, &p, Some(&gpk))?;
+                step(plan, dev.op("k_sub", &[], &[(Ia, &div_hbya.buf), (Oa, &ap.source.buf)], &[], &[], n))?;
+            }
             // a gas: the density's response to the pressure (the matrix is not symmetric any more)
             if let Some(g) = gas.as_mut() {
                 g.pressure_terms(&dev, plan, &ap, &p, &gpk, &flux_hbya, &r_at_f)?;
diff --git a/fv/src/gpu/krylov.rs b/fv/src/gpu/krylov.rs
--- a/fv/src/gpu/krylov.rs
+++ b/fv/src/gpu/krylov.rs
@@ -128,16 +128,24 @@
 pub(super) fn predicted_block(expect: usize) -> usize {
     expect.saturating_add(1).saturating_add(expect / 8)
 }
-
-/// What a solve does besides the iterations: where its matrix and start vector come from and
-/// where its answer goes (all on the device).
-pub(super) struct Job<'a> {
-    pub prog: &'a Prog,
-    pub c: Controls,
-    /// The mean of the start vector if the host has it, `None` to sum it on the device.
-    pub mean: Option<f64>,
-    /// Copy this matrix, its source and the start vector into the workspace first.
-    pub load: Option<(&'a DeviceMatrix, &'a GpuArray)>,
+
+/// What to refresh in a device workspace. Vectors is restricted to an immediate
+/// AMG repeat with unchanged coefficients and no intervening linear solve.
+#[derive(Clone, Copy)]
+pub(super) enum DeviceLoad<'a> {
+    All(&'a DeviceMatrix, &'a GpuArray),
+    Vectors(&'a GpuArray, &'a GpuArray),
+}
+
+/// What a solve does besides the iterations: where its matrix and start vector come from and
+/// where its answer goes (all on the device).
+pub(super) struct Job<'a> {
+    pub prog: &'a Prog,
+    pub c: Controls,
+    /// The mean of the start vector if the host has it, `None` to sum it on the device.
+    pub mean: Option<f64>,
+    /// Refresh before computing the initial residual. None means already loaded.
+    pub load: Option<DeviceLoad<'a>>,
     /// Copy the workspace's solution here at the end of every block (so the last block leaves the answer).
     pub store: Option<&'a GpuArray>,
 }
@@ -587,8 +595,13 @@
             enc.copy_buffer_to_buffer(&a.upper.buf, 0, &self.upper, 0, ni as u64 * rs);
             enc.copy_buffer_to_buffer(&a.lower.buf, 0, &self.lower, 0, ni as u64 * rs);
         }
-        enc.copy_buffer_to_buffer(&a.source.buf, 0, &self.b, 0, n as u64 * rs);
-        enc.copy_buffer_to_buffer(&x.buf, 0, &self.x, 0, n as u64 * rs);
+        self.encode_vectors(enc, &a.source, x);
+    }
+
+    fn encode_vectors(&self, enc: &mut wgpu::CommandEncoder, source: &GpuArray, x: &GpuArray) {
+        let bytes = self.n as u64 * self.prec.bytes() as u64;
+        enc.copy_buffer_to_buffer(&source.buf, 0, &self.b, 0, bytes);
+        enc.copy_buffer_to_buffer(&x.buf, 0, &self.x, 0, bytes);
     }

     /// Queue the copy of the workspace's solution into the device vector `x`.
@@ -607,8 +620,10 @@
         self.write_template(j.prog, &j.c, j.mean);
         let mut enc = self.encoder("solve");
         enc.copy_buffer_to_buffer(&self.sc_init, 0, &self.sc, 0, (N_SCALARS * self.prec.bytes()) as u64);
-        if let Some((a, x)) = j.load {
-            self.encode_load(&mut enc, a, x);
+        match j.load {
+            Some(DeviceLoad::All(a, x)) => self.encode_load(&mut enc, a, x),
+            Some(DeviceLoad::Vectors(b, x)) => self.encode_vectors(&mut enc, b, x),
+            None => {}
         }
         {
             let mut pass = self.ctx.begin_pass(&mut enc);
@@ -682,7 +697,7 @@
             return Ok(SolveInfo { iterations: 0, initial_residual: 0.0, final_residual: 0.0, converged: true });
         }
         let prog = self.take_prog(method);
-        let job = Job { prog: &prog, c: *c, mean: None, load: Some((a, x)), store: Some(x) };
+        let job = Job { prog: &prog, c: *c, mean: None, load: Some(DeviceLoad::All(a, x)), store: Some(x) };
         let r = self.solve_device_job(&job);
         self.put_prog(method, prog);
         r
diff --git a/fv/src/gpu/amgdev.rs b/fv/src/gpu/amgdev.rs
--- a/fv/src/gpu/amgdev.rs
+++ b/fv/src/gpu/amgdev.rs
@@ -216,9 +216,9 @@
     }

     /// Only for the immediately following non-orthogonal corrector. The caller
-    /// guarantees the same coefficients and no intervening solve. Reload A, b
-    /// and x, including the new explicit pressure correction, but keep all level
-    /// values, the coarse inverse and the program of the preceding solve.
+    /// guarantees identical coefficients and no intervening solve. Always reload
+    /// the source and the initial pressure. Only retain the three LDU buffers when
+    /// explicitly enabled and the preceding hierarchy and program are still valid.
     pub(super) fn repeat_pressure_amg(
         &mut self, a: &DeviceMatrix, x: &GpuArray, c: &Controls, method: DeviceMethod, around: &Around,
     ) -> Result<Option<(SolveInfo, Vec<Vec<u8>>)>, String> {
@@ -236,7 +236,12 @@
         }
         let cached = d.g.prog.take().unwrap();
         let t = Instant::now();
-        let job = Job { prog: &cached.1, c: *c, mean: None, load: Some((a, x)), store: Some(x) };
+        let load = if self.dispatch_options.reuse_pressure_matrix {
+            super::krylov::DeviceLoad::Vectors(&a.source, x)
+        } else {
+            super::krylov::DeviceLoad::All(a, x)
+        };
+        let job = Job { prog: &cached.1, c: *c, mean: None, load: Some(load), store: Some(x) };
         // No host decision about coarsening is needed. Queue the residual
         // and first CG block together, with the usual ACTIVE guards.
         let result = run_jobs_from(&mut [&mut *self], &[job], around, None);
diff --git a/fv/tests/gpu_simple.rs b/fv/tests/gpu_simple.rs
--- a/fv/tests/gpu_simple.rs
+++ b/fv/tests/gpu_simple.rs
@@ -289,7 +289,74 @@
         }
     }
 }
-
+
+/// Retained coefficients and the overwrite path must work independently of the
+/// pressure boundary, initial matrix contents and merged vs profiled solves.
+#[test]
+fn pressure_work_matches_reference() {
+    let Some(ctx) = device() else { return };
+    if !ctx.f64 {
+        assert!(std::env::var_os("FC_CQR_REQUIRE_DEVICE").is_none(), "FP64 required");
+        return;
+    }
+    if let Ok(expected) = std::env::var("FC_GRID_DEVICE") {
+        assert_eq!(ctx.adapter_name, expected);
+    }
+    for mixed in [false, true] {
+        for pinned in [false, true] {
+            let mut s = if pinned { cavity_2d(14, 0.01) } else { channel_2d(10, CellShape::Hex, 0.2) };
+            tight(&mut s, Precision::F64);
+            let mut baseline = gpu_for(&ctx, &s, Precision::F64, amg());
+            let mut dev = gpu_for(&ctx, &s, Precision::F64, amg()).into_device();
+            dev.set_pressure_work(true, true).unwrap();
+            dev.set_dispatch_options(false, false).unwrap();
+            let mut candidate = GpuSimple::from_device(dev, &s).unwrap();
+            let settings = AmgSettings { fuse_convert: mixed, ..AmgSettings::gpu() };
+            for g in [&mut baseline, &mut candidate] {
+                g.reuse_pressure_amg = true;
+                g.options.pressure = if mixed { gpu::DeviceMethod::PcgAmgMixed(settings) } else { gpu::DeviceMethod::PcgAmg(settings) };
+            }
+            let kernels = |g: &GpuSimple| g.plans().into_iter().find(|(name,_)| *name == "pressure matrix").unwrap().1.kernels();
+            let (old, new) = (kernels(&baseline), kernels(&candidate));
+            assert_eq!(old.len(), new.len() + 5);
+            assert!(new.contains(&"k_pressure_gather"));
+            let mut hits = 0usize;
+            for (last, profile) in [(2,false),(0,true),(2,true),(1,false)] {
+                let a = candidate.pressure_matrix();
+                for v in [&a.diag, &a.upper, &a.lower, &a.source] {
+                    v.upload(&vec![123.25; v.len * v.comps]).unwrap();
+                }
+                for g in [&mut baseline, &mut candidate] {
+                    g.profile = profile;
+                    g.non_orth_correctors = last;
+                    g.try_iterate().unwrap();
+                    assert!(g.pressure_fallback.is_none());
+                    assert_eq!(g.last_iteration().pressure_solves, last + 1);
+                }
+                assert_eq!(baseline.pressure_reuses, candidate.pressure_reuses);
+                assert!(candidate.pressure_reuses <= last);
+                hits += candidate.pressure_reuses;
+                assert_eq!(baseline.last_iteration().pressure_iterations, candidate.last_iteration().pressure_iterations);
+                let x = baseline.pressure_matrix().download().unwrap();
+                let y = candidate.pressure_matrix().download().unwrap();
+                for (aa,bb) in [(&x.diag,&y.diag), (&x.upper,&y.upper), (&x.lower,&y.lower), (&x.source,&y.source)] {
+                    assert_eq!(aa.len(), bb.len());
+                    for (a,b) in aa.iter().zip(bb.iter()) {
+                        assert!(a.is_finite() && b.is_finite());
+                        assert_eq!(a.to_bits(), b.to_bits());
+                    }
+                }
+                baseline.to_host(&mut s).unwrap();
+                let (du,dp,df) = field_diff(&s, &candidate);
+                assert!(du < 1e-11 && dp < 1e-11 && df < 1e-11);
+            }
+            assert!(hits > 0);
+            assert!(candidate.dev.set_pressure_work(false, false).is_err());
+            println!("pressure_work_ok mixed={mixed} pinned={pinned} repeats={hits}");
+        }
+    }
+}
+
 #[test]
 fn pressure_options_smoothers_match_cpu() {
     let Some(ctx) = device() else { return };
FC_DIFF_solver
git apply --check --whitespace=error-all "$root/solver.patch"
git apply --whitespace=error-all "$root/solver.patch"
sed 's/^$/ /' > "$root/diagnostics.patch" <<'FC_DIFF_diagnostics'
diff --git a/fv/src/gpu/amgmixed.rs b/fv/src/gpu/amgmixed.rs
--- a/fv/src/gpu/amgmixed.rs
+++ b/fv/src/gpu/amgmixed.rs
@@ -322,7 +322,13 @@
     pub fn mixed_dispatches(&self) -> usize {
         self.mixed.as_ref().map_or(0, |m| m.w32.damg_dispatches())
     }
-
+
+    /// Report the hierarchy used by a measurement, outside the timed loop.
+    pub fn mixed_layout(&self) -> Option<(Vec<usize>, Option<usize>)> {
+        let g = &self.mixed.as_ref()?.w32.damg.as_ref()?.g;
+        Some((g.levels.iter().map(|l| l.n).collect(), g.fused_first()))
+    }
+
     /// The number of the CPU structure the 32-bit hierarchy of the last mixed-precision solve was made from (`None` before the
     /// first); it changes when the structure is built again.
     pub fn mixed_structure(&self) -> Option<u64> {
diff --git a/fv/src/solver.rs b/fv/src/solver.rs
--- a/fv/src/solver.rs
+++ b/fv/src/solver.rs
@@ -647,7 +647,12 @@
             pressure_fallback: g.pressure_fallback.as_deref(),
         })
     }
-
+
+    #[cfg(feature = "gpu")]
+    pub fn bench_mixed_layout(&self) -> Option<(Vec<usize>, Option<usize>)> {
+        self.gpu.dev.as_ref()?.dev.work.as_ref()?.mixed_layout()
+    }
+
     /// Whether the flow is iterated on the GPU now.
     #[cfg(feature = "gpu")]
     pub fn gpu_active(&self) -> bool {
diff --git a/fv/src/gpu/simple.rs b/fv/src/gpu/simple.rs
--- a/fv/src/gpu/simple.rs
+++ b/fv/src/gpu/simple.rs
@@ -997,7 +997,11 @@
     pub fn last_iteration(&self) -> IterationInfo {
         self.info
     }
-
+
+    pub fn bench_pressure_failures(&self) -> usize {
+        self.pressure_failures
+    }
+
     /// Wall time of the phases of the last iteration (zero unless [`GpuSimple::profile`] is set).
     pub fn phase_times(&self) -> PhaseTimes {
         self.times
FC_DIFF_diagnostics
git apply --check --whitespace=error-all "$root/diagnostics.patch"
git apply --whitespace=error-all "$root/diagnostics.patch"
src=api/tests/sphere_fv.rs
test ! -e api/tests/mesh_gpu_cqr.rs
{
    echo '// SPDX-License-Identifier: AGPL-3.0-or-later'
    sed -n '15,18p;69,72p;173,202p' "$src"
    cat <<'FC_GRID_HEAD'

// Steady SST only. A batch has ten outer iterations, with identical
// limiter release and one host snapshot at the end of each batch.
#[test]
#[ignore]
fn mesh_gpu_sphere() {
    use fluidcraft_case::numerics::FvNumerics;
    use fluidcraft_fv::{auto_mesh::{generate, balance_core}, remediation::CellQuality,
        solver::{FvSolver, LIMITED_START}, solve::{AmgSettings, Smoother}};
    use std::time::Instant;
    let expected = std::env::var("FC_GRID_DEVICE").unwrap();
    let (speed, model, base_size) = (17.1_f64, "k_omega_sst", 0.5_f64);
    assert_eq!(LIMITED_START, 60);
FC_GRID_HEAD
    sed -n '22,49p' "$src"
    cat <<'FC_GRID_RUN'
    let mut plan = fluidcraft_api::fv::automated_plan(&s.case).unwrap();
    assert_eq!(plan.base_size.value, base_size);
    let mut case = s.case.clone();
    case.sync_setup();
    let setup = &case.setup;
    let region = &setup.regions.get(0).unwrap().name;
    let wall = "Part/surface";
    plan.controls.adaptive_quality = true;
    let start = Instant::now();
    let adaptive = generate(&plan).unwrap();
    let adaptive_s = start.elapsed().as_secs_f64();
    assert!(adaptive.adaptation.is_some());
    let mut balanced = adaptive.clone();
    let start = Instant::now();
    let moves = balance_core(&mut balanced, &[wall.into()], 5).unwrap().moves;
    let balance_s = start.elapsed().as_secs_f64();
    assert_eq!(adaptive.mesh.owner(), balanced.mesh.owner());
    assert_eq!(adaptive.mesh.neighbour(), balanced.mesh.neighbour());
    assert_eq!(adaptive.layers.prism_cells, balanced.layers.prism_cells);
    println!("\ngrid_build adaptive_s={adaptive_s:.3} extra_balance_s={balance_s:.3} moves={moves}");
    let grids = [("balanced", balanced)];
    let mut active = [false; 1];
    for (i, (label, grid)) in grids.iter().enumerate() {
        let mesh = &grid.mesh;
        let audit = fluidcraft_mesh::quality::audit::inspect(mesh);
        let quality = fluidcraft_mesh::quality::check(mesh);
        let hand = grid.layers.handoff.expect("missing prism-to-core report");
        let faces = mesh.patch(wall).unwrap().len;
        assert!(audit.valid() && faces > 0 && grid.layers.unlayered_faces == 0);
        assert_eq!(grid.layers.layers, plan.prism_layers.value);
        assert_eq!(faces * grid.layers.layers, grid.layers.prism_cells);
        let initial = FvSolver::new(setup, region, mesh.clone()).unwrap();
        let check = CellQuality::inspect(&initial.flow.m).unwrap();
        active[i] = check.active();
        println!("grid_quality mesh={label} n={} prisms={} jumps={} min_volume_ratio={:.6} angle={:.3} skew={:.6} below_target={} min_handoff={:.6} cqr_core={} cqr_active={}",
            mesh.n_cells(), grid.layers.prism_cells, audit.worst_jumps().count(),
            quality.min_volume_change, quality.max_non_orthogonality, quality.max_skewness,
            hand.below_target, hand.min_ratio, check.counts[3], active[i]);
        assert_eq!(hand.below_target, 0);
        assert!(!active[i], "unexpected CQR trigger on the balanced reference");
        assert_eq!((mesh.n_cells(), grid.layers.prism_cells), (61612, 25128));
    }
    // Five variants in four rounds. Reversing each pair of rounds balances time drift.
    // name, fuse conversion, initialize pressure directly, retain accepted LDU.
    let modes = [
        ("reference", false, false, false),
        ("fused",      true, false, false),
        ("init",      false,  true, false),
        ("retain",    false, false,  true),
        ("all",        true,  true,  true),
    ];
    let jobs = [0usize,1,4,2,3, 3,2,4,1,0, 2,4,0,3,1, 1,3,0,4,2];
    let mut snapshots: Vec<Option<Vec<Vec<f64>>>> = vec![None; modes.len()];
    let mut times = vec![Vec::<f64>::new(); modes.len()];
    let mut p_times = times.clone();
    let mut p_calls = vec![0u64; modes.len()];
    let mut layouts = vec![None; modes.len()];
    let mut trace = Vec::new();
    let mut worst_same = 0.0_f64;
    let mut reference_fields = Vec::new();
    let (label, grid) = &grids[0];
    let (cqr, mixed, batch, tolerance) = (false, true, 10usize, 0.01);
    for (run, &key) in jobs.iter().enumerate() {
        let (mode, fused, initialize, retain) = modes[key];
        println!("grid_start run={run} mode={mode} init={initialize} retain={retain} fusion={fused}");
        let mut solver = FvSolver::new(setup, region, grid.mesh.clone()).unwrap();
        solver.set_numerics(&FvNumerics {
            cell_quality_remediation: Some(cqr),
            pressure_tolerance: Some(tolerance),
            start_iterations: Some(LIMITED_START / batch),
            ..Default::default()
        });
        assert!(solver.flow.transient.is_none());
        let enabled = solver.flow.prepare_cell_quality().unwrap().is_some_and(|q| q.active());
        assert_eq!(enabled, cqr && active[0]);
        assert_eq!(solver.use_gpu(mixed, false).unwrap(), expected);
        solver.set_gpu_dispatch_options(true, true).unwrap();
        solver.set_gpu_mixed_cheb_fusion(fused).unwrap();
        solver.set_gpu_pressure_work(initialize, retain).unwrap();
        let mut settings = AmgSettings::gpu();
        if mixed {
            settings.smoother = Smoother::chebyshev(1);
            settings.fuse_convert = true;
        }
        solver.set_gpu_pressure_options(settings, true).unwrap();
        let mut calls = 0u64;
        let mut warm = 0.0;
        let mut end = 0.0;
        let mut pressure = 0.0;
        let mut n_p = 0usize;
        let mut reads = 0u64;
        let mut reuses = 0usize;
        let (mut cd, mut vmax, mut flux, mut residuals) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for i in 1..=100usize {
            let t = Instant::now();
            if (i-1) % batch == 0 { solver.begin_step(1.0).unwrap(); }
            let out = solver.outer_iter(&[]).unwrap();
            let before = fluidcraft_fv::gpu::stats();
            let t1 = Instant::now();
            if i % batch == 0 { solver.end_step().unwrap(); }
            let t2 = Instant::now();
            let n = fluidcraft_fv::gpu::stats().since(before).readbacks;
            assert_eq!(n, if i % batch == 0 { 1 } else { 0 });
            assert_eq!(solver.flow.limit_convection, i <= LIMITED_START);
            assert!(solver.gpu_active(), "GPU fallback {:?}", solver.take_gpu_fallback());
            let stats = solver.gpu_iteration_stats().unwrap();
            assert!(stats.pressure_fallback.is_none(), "{:?}", stats.pressure_fallback);
            assert_eq!(stats.pressure_failures, 0, "{label} {mode} at {i}");
            assert_eq!(stats.mixed_dispatches > 0, mixed);
            {
                let entry = (stats.solves.pressure_iterations, stats.pressure_queued, stats.mixed_dispatches + fused as usize, stats.pressure_reuses);
                if run == 0 { trace.push(entry); }
                else { assert_eq!(trace[i - 1], entry, "CG iterations or dispatch delta at {i}"); }
            }
            for r in out.residuals.iter().take(5) {
                assert!(r.value.is_finite());
                residuals.push(r.value);
            }
            if i > 10 {
                warm += (t2-t).as_secs_f64();
                end += (t2-t1).as_secs_f64();
                pressure += stats.pressure_seconds;
                n_p += stats.solves.pressure_iterations.iter().sum::<usize>();
                reads += n;
                calls += stats.pressure.dispatches;
                reuses += stats.pressure_reuses;
            }
            if i % 10 == 0 {
                {
                    let fields = dispatch_state(&solver, Vec::new(), Vec::new());
                    if run == 0 { reference_fields.push(fields); }
                    else {
                        let delta = dispatch_error(&reference_fields[i / 10 - 1], &fields);
                        assert!(delta <= 1e-8, "field mismatch at {i}: {delta}");
                        worst_same = worst_same.max(delta);
                    }
                }
                let f = &solver.flow;
                for v in f.u.iter().chain([&f.p]).chain(f.turbulence.as_ref().unwrap().model.fields()) {
                    assert!(v.cells.iter().chain(v.boundary.iter()).all(|x| x.is_finite()));
                }
                let u = (0..grid.mesh.n_cells()).map(|c| f.u.iter().map(|v| v.cells[c].powi(2)).sum::<f64>().sqrt()).fold(0.0_f64, f64::max);
                let d = drag(&solver, speed);
                if i > 10 {
                    assert!(f.p.cells.iter().all(|&p| p < 0.6 * speed * speed && p > -2.0 * speed * speed));
                }
                assert!(d.abs() < 2.0 && u < 2.5 * speed, "{label} {mode} at {i} Cd={d} U={u}");
                let div = fluidcraft_fv::ops::divergence(&f.m, &f.flux);
                let q = 0.5 * f.flux.iter().map(|x| x.abs()).sum::<f64>();
                assert!(q.is_finite() && q > 0.0 && div.iter().all(|x| x.is_finite()));
                cd.push(d);
                vmax.push(u);
                flux.extend([div.iter().map(|x| x.abs()).sum::<f64>() / q,
                    div.iter().map(|x| x.abs()).fold(0.0_f64, f64::max)]);
            }
        }
        assert_eq!(reads, (90 / batch) as u64);
        assert!(reuses > 0);
        let ms = warm * 1000.0 / 90.0;
        let layout = solver.bench_mixed_layout().expect("missing mixed hierarchy");
        if let Some(first) = &layouts[key] { assert_eq!(first, &layout); }
        if run != 0 { assert_eq!(layouts[0].as_ref(), Some(&layout)); }
        println!("grid_layout run={run} mode={mode} levels={:?} first_fused={:?} pressure_calls_per_step={:.2}",
            layout.0, layout.1, calls as f64 / 90.0);
        layouts[key] = Some(layout);
        times[key].push(ms);
        p_times[key].push(pressure * 1000.0 / 90.0);
        p_calls[key] += calls;
        println!("grid_run run={run} mesh={label} mode={mode} ms={ms:.3} pressure_ms={:.3} end_ms={:.3} end_reads={reads} p_iters={:.2} reuses={reuses} cd100={:.8} rel_l1={:.4e} max_abs={:.4e}",
            pressure * 1000.0 / 90.0, end * 1000.0 / 90.0, n_p as f64 / 90.0, cd[9], flux[18], flux[19]);
        assert_eq!(solver.flow.turbulence.as_ref().unwrap().model.fields()[0].name.as_str(), "k");
        let mut state = dispatch_state(&solver, cd, vmax);
        state.push(residuals);
        state.push(flux);
        if let Some(first) = &snapshots[key] {
            worst_same = worst_same.max(dispatch_error(first, &state));
        } else {
            assert_eq!(dispatch_error(&state, &state), 0.0);
            snapshots[key] = Some(state);
        }
    }
    let median = |v: &[f64]| {
        assert_eq!(v.len(), 4);
        let mut w = v.to_vec();
        w.sort_by(f64::total_cmp);
        (w[1]+w[2])/2.0
    };
    let reference = snapshots[0].as_ref().unwrap();
    let base = median(&times[0]);
    for (key, &(name,_,_,_)) in modes.iter().enumerate() {
        let ms = median(&times[key]);
        let pressure_ms = median(&p_times[key]);
        let v = &times[key];
        let state = snapshots[key].as_ref().unwrap();
        let err = dispatch_error(reference, state);
        worst_same = worst_same.max(err);
        let saved = 100.0*(1.0 - ms/base);
        let faster = v.iter().zip(times[0].iter()).filter(|(a,b)| a < b).count();
        let fewer = (p_calls[0] as f64 - p_calls[key] as f64) / 360.0;
        println!("grid_time mode={name} ms_samples={v:.4?} median_ms={ms:.4} pressure_ms={pressure_ms:.4} saved_pct={saved:.3} faster_rounds={faster}/4 fewer_calls={fewer:.2} cd100={:.8} max_scaled={err:e}",state[0][9]);
    }
    assert!(p_calls[1] < p_calls[0], "no down-conversion fusion");
    assert!(p_calls[2] < p_calls[0], "no assembly dispatches removed");
    assert_eq!(p_calls[3], p_calls[0], "copies should not affect dispatch count");
    assert_eq!(p_calls[0] - p_calls[4], (p_calls[0] - p_calls[1]) + (p_calls[0] - p_calls[2]));
    assert!(worst_same <= 1e-8, "discard timings; compared fields diverged {worst_same:e}");
    let m = &grids[0].1.mesh;
    let rows = (m.n_cells() + 2 * m.neighbour().len()) * 8;
    println!("grid_checks runs=20 repeat_and_equivalent={worst_same:e} saved_ldu_bytes_per_reuse={rows} no_method_change=true");
}
FC_GRID_RUN
} > api/tests/mesh_gpu_cqr.rs
# Reuse the CPU benchmark's mesh, boundary values, relaxation and Simple constructor.
{
cat <<'FC_CAVITY_HEAD'

#[test]
#[ignore]
fn cavity_shared() {
    use fluidcraft_fv::{gpu::{self, FvDevice, GpuSimple, DeviceMethod, Precision},
        solve::{AmgSettings, Smoother}, simple::{Simple, Settings, FlowBc}, FvMesh};
    use fluidcraft_mesh::{block::BlockMesh, PatchKind};
    use std::time::Instant;
    let n: usize = std::env::var("FC_CAVITY").unwrap().parse().unwrap();
    let k: usize = std::env::var("FC_CPU_THREADS").unwrap().parse().unwrap();
    assert!([128,256].contains(&n) && [1,2,4].contains(&k));
    let series = std::env::var("FC_SERIES").unwrap();
    let fixed = series == "fixed";
    let (re, tol, max_it) = if fixed { (1000.0, 1e-12, 200usize) } else { (1000.0, 1e-8, 5000usize) };
    println!("\ncavity_setup n={n} series={series} Re={re} tol={tol:e} cap={max_it} pool={k}");
    let make = || {
FC_CAVITY_HEAD
sed -n '21,39p' fv/examples/cavity_bench.rs | sed 's/let mut s = Simple::new/let s = Simple::new/'
cat <<'FC_CAVITY_RUN'
        assert_eq!(s.m.n_cells(), n*n);
        s
    };
    let fields = |v: &Simple| {
        let mut p = v.p.cells.clone();
        let mean = p.iter().sum::<f64>() / p.len() as f64;
        p.iter_mut().for_each(|x| *x -= mean);
        vec![v.u[0].cells.clone(), v.u[1].cells.clone(), p, v.flux.clone()]
    };
    // As in cavity_bench, construct the pool and the mesh before timing.
    let pool = rayon::ThreadPoolBuilder::new().num_threads(k).build().unwrap();
    let mut cpu = make();
    let (it, r, cpu_s) = pool.install(|| {
        let start = Instant::now();
        let (it, r) = cpu.solve(tol, max_it, |_, _| {});
        (it, r, start.elapsed().as_secs_f64())
    });
    drop(pool);
    println!("\ncavity_cpu n={n} threads={k} it={it} converged={} solver_s={cpu_s:.5} ms={:.4} {r:?}",
        r.below(2,tol), 1000.0*cpu_s/it as f64);
    let cpu_ok = r.p.is_finite() && r.continuity.is_finite() && r.u.iter().all(|x| x.is_finite())
        && if fixed { it == max_it } else { r.below(2,tol) };
    let expected = std::env::var("FC_GRID_DEVICE").unwrap();
    let ctx = gpu::context().unwrap();
    assert!(ctx.f64);
    assert_eq!(ctx.adapter_name, expected);
    let baseline = fields(&cpu);
    let mut all_ok = cpu_ok;
    let mut fp64 = None;
    for (mode,mixed,fast) in [("fp64",false,false),("fp64_init",false,true),("mixed_fused",true,true)] {
        let mut s = make();
        let setup = Instant::now();
        let mut dev = FvDevice::new(&ctx, &s.m, Precision::F64).unwrap();
        dev.set_dispatch_options(true,true).unwrap();
        dev.set_mixed_cheb_fusion(mixed).unwrap();
        dev.set_pressure_work(fast, false).unwrap();
        let mut g = GpuSimple::from_device(dev, &s).unwrap();
        assert_eq!((g.dims,g.non_orth_correctors), (2,0));
        if mixed {
            let mut st = AmgSettings::gpu();
            st.smoother = Smoother::chebyshev(1);
            st.fuse_convert = true;
            g.options.pressure = DeviceMethod::PcgAmgMixed(st);
        }
        let setup_s = setup.elapsed().as_secs_f64();
        let (mut failures,mut p_it) = (0usize,0usize);
        let start = Instant::now();
        let mut last = None;
        for i in 1..=max_it {
            let r = g.try_iterate().unwrap();
            assert!(g.pressure_fallback.is_none(), "pressure fallback {:?}", g.pressure_fallback);
            assert!(r.p.is_finite() && r.continuity.is_finite() && r.u.iter().all(|x| x.is_finite()));
            let info = g.last_iteration();
            assert_eq!(info.pressure_solves, 1);
            p_it += info.pressure_iterations[0];
            failures += g.bench_pressure_failures();
            last = Some((i,r));
            if r.below(2, tol) { break; }
        }
        let resident_s = start.elapsed().as_secs_f64();
        g.to_host(&mut s).unwrap();
        let solver_s = start.elapsed().as_secs_f64();
        let total_s = setup.elapsed().as_secs_f64();
        let (it, r) = last.unwrap();
        let ok = failures == 0 && if fixed { it == max_it } else { r.below(2,tol) };
        all_ok &= ok;
        let got = fields(&s);
        if !fast {
            fp64 = Some((it, p_it, got.clone()));
        } else if !mixed {
            let (ref_it, ref_p, fields) = fp64.as_ref().unwrap();
            let diff = dispatch_error(fields, &got);
            println!("cavity_same_method fp64_vs_init max_scaled={diff:e}");
            assert_eq!((*ref_it, *ref_p), (it, p_it));
            assert!(diff <= 1e-8);
        }
        let err = |i: usize| dispatch_error(&baseline[i..i+1], &got[i..i+1]);
        println!("cavity_gpu n={n} mode={mode} it={it} converged={} p_failures={failures} p_iterations={p_it} setup_s={setup_s:.5} resident_s={resident_s:.5} solver_incl_pull_s={solver_s:.5} total_s={total_s:.5} ms={:.4} u_err={:.5e} v_err={:.5e} p_err={:.5e} flux_err={:.5e} {r:?}",
            r.below(2,tol), 1000.0*solver_s/it as f64, err(0),err(1),err(2),err(3));
    }
    assert!(all_ok, "discard timing comparisons: an outer limit or pressure failure was reached");
    println!("cavity_checks n={n} series={series} reached_target=true inspect_fields=true");
}
FC_CAVITY_RUN
} >> api/tests/mesh_gpu_cqr.rs
# Each run still uses the existing device/precision gate and WSL lock.
sed -i -e 's/|gpu_\.\*bench/|cavity_bench|dfg2d2|mesh_gpu_cqr|gpu_smoother|gpu_.*bench/g' scripts/test-cell-quality.sh
sed -n '1p;7,8p;22,46p;54,57p' scripts/test-cell-quality.sh > scripts/local-fusion.sh
cat >> scripts/local-fusion.sh <<'FC_TEST'
export FC_CQR_REQUIRE_DEVICE=1
unset DIM PSOLVER PASSES POOL
test_cqr -p fluidcraft-fv --features gpu --test gpu_simple pressure_options_ | tee "$FC_RUN/pressure.log"
grep -q '^test result: ok. 2 passed; 0 failed;' "$FC_RUN/pressure.log"
test_cqr -p fluidcraft-fv --features gpu --test gpu_simple pressure_work_matches_reference | tee "$FC_RUN/work.log"
[[ $(grep -c '^pressure_work_ok ' "$FC_RUN/work.log") == 4 ]]
test_cqr -p fluidcraft-fv --features gpu --test gpu_smoother mixed_down_cheb_equivalence | tee "$FC_RUN/units.log"
[[ $(grep -c '^fusion_ok ' "$FC_RUN/units.log") == 4 ]]
check_idle
case "$FC_CAVITY" in
    0) name=mesh_gpu_sphere ;;
    128|256) name=cavity_shared ;;
    *) echo "Choose 0, 128 or 256" >&2; exit 2 ;;
esac
cargo test --locked --release -p fluidcraft-api --test mesh_gpu_cqr "$name" -- --ignored --exact --nocapture --test-threads=1
FC_TEST
cat >> scripts/test-wsl-vulkan.sh <<'FC_END'

export FC_GRID_DEVICE="$device"
bash scripts/local-fusion.sh 2>&1 | tee "$log/fusion.log"
if [[ $FC_CAVITY == 0 ]]; then
    grep -q '^grid_checks runs=20 ' "$log/fusion.log"
else
    grep -q '^cavity_checks ' "$log/fusion.log"
fi
FC_END
bash -n scripts/local-fusion.sh
bash -n scripts/test-wsl-vulkan.sh
git add -N api/tests/mesh_gpu_cqr.rs scripts/local-fusion.sh
git diff --check
git diff --binary -- fv api/tests/mesh_gpu_cqr.rs scripts > "$root/experiment.patch"
cat > "$root/measure.sh" <<'FC_MEASURE'
#!/usr/bin/env bash
set -euo pipefail
umask 077
here=$(cd "$(dirname "$0")" && pwd)
cd "$here/run"
export FC_CAVITY="${1:-0}" FC_CPU_THREADS="${2:-1}"
[[ "$FC_CAVITY" =~ ^(0|128|256)$ && "$FC_CPU_THREADS" =~ ^(1|2|4)$ ]] || exit 2
export FC_SERIES="${3:-fixed}"
[[ "$FC_SERIES" == fixed || "$FC_SERIES" == converge ]] || exit 2
export CQR_THREADS=2
export FC_RUN
FC_RUN=$(mktemp -d "$here/log.XXXXXXXX")
echo "Directory: $FC_RUN"
cp "$here/revisions.txt" "$FC_RUN/run.log"
printf 'GPU host threads=2, cavity_size=%s, cavity CPU pool=%s\n' "$FC_CAVITY" "$FC_CPU_THREADS" >> "$FC_RUN/run.log"
rustc --version >> "$FC_RUN/run.log"
bash scripts/test-wsl-vulkan.sh 'RTX 4070 Ti' 2>&1 | tee -a "$FC_RUN/run.log"
grep -E '^(PR81=|GPU host|rustc |Verified channel|pressure_work_ok|fusion_|grid_(build|quality|layout|time|checks) |cavity_)' "$FC_RUN/run.log" | tee "$FC_RUN/summary.txt"
printf 'Summary: %s/summary.txt\nFull log: %s/run.log\n' "$FC_RUN" "$FC_RUN"
FC_MEASURE
printf 'PR81=%s solver=%s\n' "$mesh" "$gpu" > "$root/revisions.txt"
bash -n "$root/measure.sh"
printf 'Solver patch: %s/solver.patch\nAll changes: %s/experiment.patch\n' "$root" "$root"
printf 'Sphere: bash %s/measure.sh\nCavity 128 (200 iterations): bash %s/measure.sh 128 1 fixed\nCavity 256 (200 iterations): bash %s/measure.sh 256 1 fixed\nCavity 128 (convergence): bash %s/measure.sh 128 1 converge\n' "$root" "$root" "$root" "$root"
if [[ ${FC_PREPARE_ONLY:-0} != 1 ]]; then bash "$root/measure.sh"; fi
FC_SETUP_21
