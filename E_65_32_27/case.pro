/* -------------------------------------------------------------------
   Magnetostatic Analysis - Auto-generated from case.json

   Windings: Inductor: 11 turns × 2 parallel @ 17.608169535048212A
   Material: Linear, murCore=3000

   To compute the solution:
       getdp case -solve MagSta_a
       getdp case -pos Map_a
   ------------------------------------------------------------------- */

Group {
  // Physical regions from mesh
  Air          = Region[ 101 ];
  Core         = Region[ 102 ];
  AirInf       = Region[ 111 ];
  Surface_Inf  = Region[ 1102 ]; // Outer boundary (Dirichlet condition)

  // Per-turn winding regions
  Inductor_N10_neg = Region[ 1019 ];
  Inductor_N10_pos = Region[ 1018 ];
  Inductor_N11_neg = Region[ 1021 ];
  Inductor_N11_pos = Region[ 1020 ];
  Inductor_N1_neg = Region[ 1001 ];
  Inductor_N1_pos = Region[ 1000 ];
  Inductor_N2_neg = Region[ 1003 ];
  Inductor_N2_pos = Region[ 1002 ];
  Inductor_N3_neg = Region[ 1005 ];
  Inductor_N3_pos = Region[ 1004 ];
  Inductor_N4_neg = Region[ 1007 ];
  Inductor_N4_pos = Region[ 1006 ];
  Inductor_N5_neg = Region[ 1009 ];
  Inductor_N5_pos = Region[ 1008 ];
  Inductor_N6_neg = Region[ 1011 ];
  Inductor_N6_pos = Region[ 1010 ];
  Inductor_N7_neg = Region[ 1013 ];
  Inductor_N7_pos = Region[ 1012 ];
  Inductor_N8_neg = Region[ 1015 ];
  Inductor_N8_pos = Region[ 1014 ];
  Inductor_N9_neg = Region[ 1017 ];
  Inductor_N9_pos = Region[ 1016 ];

  // Abstract regions for formulation
  Vol_Mag        = Region[ {Air, AirInf, Core, Inductor_N10_neg, Inductor_N10_pos, Inductor_N11_neg, Inductor_N11_pos, Inductor_N1_neg, Inductor_N1_pos, Inductor_N2_neg, Inductor_N2_pos, Inductor_N3_neg, Inductor_N3_pos, Inductor_N4_neg, Inductor_N4_pos, Inductor_N5_neg, Inductor_N5_pos, Inductor_N6_neg, Inductor_N6_pos, Inductor_N7_neg, Inductor_N7_pos, Inductor_N8_neg, Inductor_N8_pos, Inductor_N9_neg, Inductor_N9_pos} ];
  Vol_S_Mag      = Region[ {Inductor_N10_neg, Inductor_N10_pos, Inductor_N11_neg, Inductor_N11_pos, Inductor_N1_neg, Inductor_N1_pos, Inductor_N2_neg, Inductor_N2_pos, Inductor_N3_neg, Inductor_N3_pos, Inductor_N4_neg, Inductor_N4_pos, Inductor_N5_neg, Inductor_N5_pos, Inductor_N6_neg, Inductor_N6_pos, Inductor_N7_neg, Inductor_N7_pos, Inductor_N8_neg, Inductor_N8_pos, Inductor_N9_neg, Inductor_N9_pos} ];  // All winding turns (for post-processing)
  Vol_S_Mag_pos  = Region[ {Inductor_N10_pos, Inductor_N11_pos, Inductor_N1_pos, Inductor_N2_pos, Inductor_N3_pos, Inductor_N4_pos, Inductor_N5_pos, Inductor_N6_pos, Inductor_N7_pos, Inductor_N8_pos, Inductor_N9_pos} ];  // Stranded positive current sources
  Vol_S_Mag_neg  = Region[ {Inductor_N10_neg, Inductor_N11_neg, Inductor_N1_neg, Inductor_N2_neg, Inductor_N3_neg, Inductor_N4_neg, Inductor_N5_neg, Inductor_N6_neg, Inductor_N7_neg, Inductor_N8_neg, Inductor_N9_neg} ];  // Stranded negative current sources
  Sur_Dir_Mag    = Region[ Surface_Inf ];
  Sur_Neu_Mag    = Region[ {} ]; // empty
  DomainNL       = Region[ {} ];  // Empty (linear mode)
  Vol_C_Mag      = Region[ {} ];  // Empty (no massive conductors)
  Vol_C_Mag_winding = Region[ {} ];  // No massive windings

  // Per-winding combined regions for inductance calculation
  Vol_S_Mag_Inductor = Region[ {Inductor_N10_neg, Inductor_N10_pos, Inductor_N11_neg, Inductor_N11_pos, Inductor_N1_neg, Inductor_N1_pos, Inductor_N2_neg, Inductor_N2_pos, Inductor_N3_neg, Inductor_N3_pos, Inductor_N4_neg, Inductor_N4_pos, Inductor_N5_neg, Inductor_N5_pos, Inductor_N6_neg, Inductor_N6_pos, Inductor_N7_neg, Inductor_N7_pos, Inductor_N8_neg, Inductor_N8_pos, Inductor_N9_neg, Inductor_N9_pos} ];
}

Function {
  // Standard SI units with geometry in meters
  mu0 = 4.e-7 * Pi;  // [H/m]

  // Nonlinear solver flag (0=linear, 1=nonlinear B-H curve)
  Flag_NL = 0;

  // Material properties
  murCore = DefineNumber[3000, Name "Model parameters/Mur core",
                         Help "Magnetic relative permeability of Core"];

  // Reluctivity for air and winding regions
  nu [ Region[{Air, Inductor_N10_neg, Inductor_N10_pos, Inductor_N11_neg, Inductor_N11_pos, Inductor_N1_neg, Inductor_N1_pos, Inductor_N2_neg, Inductor_N2_pos, Inductor_N3_neg, Inductor_N3_pos, Inductor_N4_neg, Inductor_N4_pos, Inductor_N5_neg, Inductor_N5_pos, Inductor_N6_neg, Inductor_N6_pos, Inductor_N7_neg, Inductor_N7_pos, Inductor_N8_neg, Inductor_N8_pos, Inductor_N9_neg, Inductor_N9_pos, AirInf}] ]  = 1. / mu0;

  // Core: linear material (constant permeability)
  nu [ Core ]  = 1. / (murCore * mu0);

  // Steinmetz core loss parameters
  // Steinmetz: P = k × f^α × B^β [W/m³]
  // iGSE: P = (ki/T) × ΔB^(β-α) × ∫|dB/dt|^α dt [W/m³]
  Steinmetz_k = 1.398447475615651;
  Steinmetz_alpha = 1.477098155192831;
  Steinmetz_beta = 2.8590390773462127;
  Steinmetz_ki = 0.06352076490634802;
  Core_Frequency = 100000;  // [Hz] for core loss period

  // Conductivity [S/m] (for DC loss and eddy current calculations)
  sigma [ Core ] = 0;
  sigma [ Region[{Inductor_N10_neg, Inductor_N10_pos, Inductor_N11_neg, Inductor_N11_pos, Inductor_N1_neg, Inductor_N1_pos, Inductor_N2_neg, Inductor_N2_pos, Inductor_N3_neg, Inductor_N3_pos, Inductor_N4_neg, Inductor_N4_pos, Inductor_N5_neg, Inductor_N5_pos, Inductor_N6_neg, Inductor_N6_pos, Inductor_N7_neg, Inductor_N7_pos, Inductor_N8_neg, Inductor_N8_pos, Inductor_N9_neg, Inductor_N9_pos}] ] = 59000000.0;
  sigma [ Region[{Air, AirInf}] ] = 0;  // Non-conducting

  // Current used for inductance calculation (L = Phi / inductanceCalcCurrent)
  inductanceCalcCurrent = 1e-6;

  // Electrical specifications
  // Per-winding currents (for inductance calculation)
  InductorWindingCurrent = DefineNumber[17.608169535048212, Name "Model parameters/InductorWindingCurrent [A]",
                         Help "Current for Inductor winding [A]"];

  // Winding parameters (nParallel is for reference only - geometry handles current distribution)
  // Current density: nTurns * Current / SurfaceArea[] [A/m^2]
  // Note: Current is total per turn, auto-distributes among parallel conductors via SurfaceArea[]

  // Inductor: 11 turns total, 2 parallel conductor(s)

  // Per-turn current density (each region = all parallel conductors for one turn)
  js_fct[ Inductor_N10_neg ] = -1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N10_neg ] = 1;
  Idir[ Inductor_N10_neg ] = -1;
  js_fct[ Inductor_N10_pos ] = 1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N10_pos ] = 1;
  Idir[ Inductor_N10_pos ] = 1;
  js_fct[ Inductor_N11_neg ] = -1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N11_neg ] = 1;
  Idir[ Inductor_N11_neg ] = -1;
  js_fct[ Inductor_N11_pos ] = 1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N11_pos ] = 1;
  Idir[ Inductor_N11_pos ] = 1;
  js_fct[ Inductor_N1_neg ] = -1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N1_neg ] = 1;
  Idir[ Inductor_N1_neg ] = -1;
  js_fct[ Inductor_N1_pos ] = 1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N1_pos ] = 1;
  Idir[ Inductor_N1_pos ] = 1;
  js_fct[ Inductor_N2_neg ] = -1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N2_neg ] = 1;
  Idir[ Inductor_N2_neg ] = -1;
  js_fct[ Inductor_N2_pos ] = 1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N2_pos ] = 1;
  Idir[ Inductor_N2_pos ] = 1;
  js_fct[ Inductor_N3_neg ] = -1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N3_neg ] = 1;
  Idir[ Inductor_N3_neg ] = -1;
  js_fct[ Inductor_N3_pos ] = 1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N3_pos ] = 1;
  Idir[ Inductor_N3_pos ] = 1;
  js_fct[ Inductor_N4_neg ] = -1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N4_neg ] = 1;
  Idir[ Inductor_N4_neg ] = -1;
  js_fct[ Inductor_N4_pos ] = 1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N4_pos ] = 1;
  Idir[ Inductor_N4_pos ] = 1;
  js_fct[ Inductor_N5_neg ] = -1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N5_neg ] = 1;
  Idir[ Inductor_N5_neg ] = -1;
  js_fct[ Inductor_N5_pos ] = 1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N5_pos ] = 1;
  Idir[ Inductor_N5_pos ] = 1;
  js_fct[ Inductor_N6_neg ] = -1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N6_neg ] = 1;
  Idir[ Inductor_N6_neg ] = -1;
  js_fct[ Inductor_N6_pos ] = 1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N6_pos ] = 1;
  Idir[ Inductor_N6_pos ] = 1;
  js_fct[ Inductor_N7_neg ] = -1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N7_neg ] = 1;
  Idir[ Inductor_N7_neg ] = -1;
  js_fct[ Inductor_N7_pos ] = 1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N7_pos ] = 1;
  Idir[ Inductor_N7_pos ] = 1;
  js_fct[ Inductor_N8_neg ] = -1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N8_neg ] = 1;
  Idir[ Inductor_N8_neg ] = -1;
  js_fct[ Inductor_N8_pos ] = 1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N8_pos ] = 1;
  Idir[ Inductor_N8_pos ] = 1;
  js_fct[ Inductor_N9_neg ] = -1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N9_neg ] = 1;
  Idir[ Inductor_N9_neg ] = -1;
  js_fct[ Inductor_N9_pos ] = 1 * InductorWindingCurrent / SurfaceArea[];
  NbWires[ Inductor_N9_pos ] = 1;
  Idir[ Inductor_N9_pos ] = 1;

  // Depth for 2D analysis (from case_config.json model_depth)
  Lz = 0.047;  // [m]

  // Symmetry factor: 1 for full model, 2 for half model
  SymmetryFactor = 1;
}

// Infinite shell transformation parameters (in meters)
rInt = 7.89559481e-02;  // Inner radius of AirInf [m]
rExt = 8.68515429e-02;  // Outer radius of AirInf [m]
Cx = 0.;          // Center x-coordinate [m]
Cy = 0.;          // Center y-coordinate [m]
Cz = 0.;          // Center z-coordinate [m]

Constraint {
  { Name Dirichlet_a_Mag;
    Case {
      { Region Sur_Dir_Mag ; Value 0.; }
    }
  }
  { Name SourceCurrentDensityZ_pos;
    Case {
      { Region Vol_S_Mag_pos ; Value js_fct[]; }
    }
  }
  { Name SourceCurrentDensityZ_neg;
    Case {
      { Region Vol_S_Mag_neg ; Value js_fct[]; }
    }
  }
}

// Include reusable 2D magnetostatic formulation
Include "/home/asepahvand/repos/InMagneticsFEM/includes/magstat_2d_a.pro";

Resolution {
  { Name MagSta_a;
    System {
      { Name Sys_Mag; NameOfFormulation Magnetostatics_a_2D; }
    }
    Operation {
      If(Flag_NL)
        // Nonlinear: Newton-Raphson iteration
        IterativeLoop[Nb_max_iter, stop_criterion, relaxation_factor] {
          GenerateJac[Sys_Mag]; SolveJac[Sys_Mag];
        }
      EndIf
      If(!Flag_NL)
        // Linear: direct solve
        Generate[Sys_Mag]; Solve[Sys_Mag];
      EndIf
      SaveSolution[Sys_Mag];
    }
  }
}

// ============================================================================
// Per-winding Inductance PostProcessing
// ============================================================================

PostProcessing {
  { Name MagSta_Inductance; NameOfFormulation Magnetostatics_a_2D;
    PostQuantity {
      // Effective inductance for Inductor: L = Phi / InductorWindingCurrent [mH]
      { Name L_eff_Inductor;
        Value {
          Integral { [ SymmetryFactor * Lz * Idir[] * NbWires[] / SurfaceArea[] * CompZ[{a}] / InductorWindingCurrent * 1000 ];
            In Vol_S_Mag_Inductor; Jacobian Vol; Integration Int; }
        }
      }
      // Matrix inductance for Inductor: L = Phi / inductanceCalcCurrent [mH]
      { Name L_Inductor;
        Value {
          Integral { [ SymmetryFactor * Lz * Idir[] * NbWires[] / SurfaceArea[] * CompZ[{a}] / inductanceCalcCurrent * 1000 ];
            In Vol_S_Mag_Inductor; Jacobian Vol; Integration Int; }
        }
      }
    }
  }
}

PostOperation {
  // Effective inductance at operating current
  { Name Map_EffectiveInductance; NameOfPostProcessing MagSta_Inductance;
    Operation {
      Print[ L_eff_Inductor[Vol_S_Mag_Inductor], OnGlobal, Format Table,
        File "Inductance_eff_Inductor.dat" ];
    }
  }

  // For inductance matrix sweep
  { Name Map_Inductance; NameOfPostProcessing MagSta_Inductance;
    Operation {
      Print[ L_Inductor[Vol_S_Mag_Inductor], OnGlobal, Format Table,
        File "Inductance_Inductor.dat" ];
    }
  }
}
