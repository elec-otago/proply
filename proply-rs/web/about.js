// Static physics and usage description shown on the About tab.

export const ABOUT_HTML = `
  <div class="about-grid">
    <section class="about-card about-card-lead">
      <h3>What this simulator computes</h3>
      <p>This app <strong>designs a propeller geometry</strong> for a chosen operating
        condition — it is not a time-stepping flow animation. It sizes the chord, twist,
        camber and thickness distribution of the blades so the rotor absorbs the motor's
        torque at the operating speed and produces the most thrust it can there (at a
        fixed operating point, shaft power <code>Q·ω</code> is fixed, so maximum efficiency
        and maximum thrust coincide). The result is written as a watertight NURBS
        STEP (AP242) solid.</p>
      <p>The whole pipeline — solver, airfoil polars and CAD writer — is compiled to
        WebAssembly and runs locally in your browser. Nothing is uploaded anywhere.</p>
    </section>

    <section class="about-card">
      <h3>Motor and operating condition</h3>
      <ul>
        <li><strong>Electric Motor:</strong> a DC motor model from its speed constant
          <code>Kv</code>, applied voltage, no-load current and winding resistance.
          <strong>Other Motor</strong> instead prescribes torque and RPM directly.</li>
        <li>Forward airspeed sets the freestream inflow; altitude sets air density and
          kinematic viscosity. Blade count, tip and hub radii, trailing-edge gap and
          scimitar (sweep) are set on the Design tab.</li>
      </ul>
    </section>

    <section class="about-card">
      <h3>Aerodynamic model</h3>
      <ul>
        <li><strong>Lifting-line loop (default):</strong> each blade carries a radial
          distribution of bound circulation trailing a helical vortex sheet. Averaged
          around the circle, the sheet induces axial and swirl velocities at each station
          through an annulus momentum balance, corrected for the finite blade count by
          Prandtl's tip-loss factor. Circulation is ramped smoothly to zero near the hub.
          The attack angle is prescribed near each section's best lift-to-drag angle and
          the exported twist is the local inflow angle plus that attack angle; the
          finished blade is re-analysed at its exported pitch.</li>
        <li><strong>Blade-element momentum (BEM) loop</strong> (uncheck “Lifting-line design
          loop”): the classic annular method — each radial element's 2-D airfoil lift and
          drag are balanced against the axial and angular momentum of its streamtube,
          with empirical Prandtl tip/hub loss factors.</li>
      </ul>
    </section>

    <section class="about-card about-card-wide">
      <h3>Airfoil polars (cl and cd)</h3>
      <ul>
        <li><strong>Plate polars</strong> (toggle in the control bar, on by default) use the
          analytic flat-plate model <code>cl = 2πα</code>, <code>cd = 1.28|sin α|</code> —
          very fast, but independent of foil camber and with no viscous stall.</li>
        <li>Unchecked, polars come from viscous XFOIL boundary-layer/panel sweeps computed
          in WebAssembly by <strong>rust-foil</strong> (e<sup>n</sup> transition with
          <code>Ncrit = 9</code>), swept from −20° to +20° angle of attack at 20
          log-spaced Reynolds numbers from 30,000 to 2,000,000. Interpolation is
          shape-preserving cubic (PCHIP) in angle of attack and log-linear between
          Reynolds buckets.</li>
        <li>Polar sections are simulated <strong>incompressible</strong>, so a polar depends on
          the section shape and Reynolds number alone. Outside the reliable polar
          envelope — high angles of attack (smoothly blended over 18°–33° past the last
          converged point), Reynolds number below 30,000 (blending down to a pure plate
          at 10,000), or Mach above 0.97 — the model falls back to a flat plate plus a
          thickness-dependent separated-drag term. Sections that fail to converge are
          filled in from nearby Reynolds polars where possible, or use that same
          fallback.</li>
        <li>Computed polars (including records of failed sweeps) are cached in IndexedDB
          the moment each sweep finishes. Stopping a design therefore keeps every polar
          already simulated, so the next run resumes that work from cache.</li>
      </ul>
    </section>

    <section class="about-card about-card-wide">
      <h3>Blade sections and thickness</h3>
      <p>Station profiles can be NACA 4-series, CST (Kulfan) or ARA-D sections. By default
        thickness follows a geometric power law; “Mechanical thickness” instead sizes
        thickness from a cantilever-beam bending model of the blade's own thrust load
        (elastic modulus, tip-deflection limit and minimum thickness fraction). Below
        Reynolds ≈ 100,000 simulated drag tends to drop faster than measured drag, so
        small, slow propellers are less accurate than full-size ones.</p>
    </section>
  </div>
`;
