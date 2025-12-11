/* -------------------------------------------------------------------
   Reusable 2D Magnetostatic Formulation (Vector Potential a)

   Features:
   - 2D planar magnetostatic field computation using vector potential
   - Multiple current source support (positive/negative windings)
   - Infinite shell transformation support
   - Nonlinear B-H curve support with Newton-Raphson iteration
   - Standard post-processing outputs (a, b, h, norm_b, js)

   Required from calling context:
   - Groups: Vol_Mag, Vol_S_Mag_pos, Vol_S_Mag_neg, Sur_Dir_Mag, Sur_Neu_Mag, AirInf
   - Groups (nonlinear): DomainNL (regions with nonlinear B-H curve)
   - Functions: nu[], js_fct[]
   - Functions (nonlinear): dhdb_NL[] (Jacobian for Newton-Raphson)
   - Constants: rInt, rExt, Cx, Cy, Cz
   - Constants (nonlinear): Flag_NL (0=linear, 1=nonlinear)
   - Constraints: Dirichlet_a_Mag, SourceCurrentDensityZ_pos, SourceCurrentDensityZ_neg
   ------------------------------------------------------------------- */

// Abstract interface - must be defined before including this file
Group {
  DefineGroup[
    Vol_Mag, Vol_S_Mag_pos, Vol_S_Mag_neg, Vol_S_Mag,
    Sur_Dir_Mag, Sur_Neu_Mag, Air, AirInf, Core,
    DomainNL,  // Nonlinear domain (core with B-H curve)
    Surf_Sym   // Symmetry plane (for half-model BC)
  ];
}

Function {
  DefineConstant[rInt, rExt, Cx, Cy, Cz, Lz = 1, SymmetryFactor = 1];
  // Nonlinear solver parameters (following getdp_extras/models/Inductor)
  DefineConstant[
    Flag_NL = 0,              // 0=linear, 1=nonlinear B-H curve
    Nb_max_iter = 30,         // Max Newton-Raphson iterations
    stop_criterion = 1e-5,    // Convergence tolerance
    relaxation_factor = 1     // Relaxation factor for NR iteration
  ];
  DefineFunction[nu, js_fct, NbWires, Idir, dhdb_NL, sigma];
}

// Internal groups for formulation
Group {
  Dom_Hcurl_a_Mag_2D = Region[ {Vol_Mag, Sur_Neu_Mag} ];
  DomainDummy = Region[ 99999 ]; // Dummy region for global quantities
}

FunctionSpace {
  { Name Hcurl_a_Mag_2D; Type Form1P; // Magnetic vector potential a
    BasisFunction {
      { Name se; NameOfCoef ae; Function BF_PerpendicularEdge;
        Support Dom_Hcurl_a_Mag_2D ; Entity NodesOf[ All ]; }
    }
    Constraint {
      { NameOfCoef ae; EntityType NodesOf;
        NameOfConstraint Dirichlet_a_Mag; }
    }
  }

  { Name Hregion_j_Mag_pos; Type Vector; // Current density (positive)
    BasisFunction {
      { Name sr; NameOfCoef jsr; Function BF_RegionZ;
        Support Vol_S_Mag_pos; Entity Vol_S_Mag_pos; }
    }
    Constraint {
      { NameOfCoef jsr; EntityType Region;
        NameOfConstraint SourceCurrentDensityZ_pos; }
    }
  }

  { Name Hregion_j_Mag_neg; Type Vector; // Current density (negative)
    BasisFunction {
      { Name sr; NameOfCoef jsr; Function BF_RegionZ;
        Support Vol_S_Mag_neg; Entity Vol_S_Mag_neg; }
    }
    Constraint {
      { NameOfCoef jsr; EntityType Region;
        NameOfConstraint SourceCurrentDensityZ_neg; }
    }
  }
}

Jacobian {
  { Name Vol ;
    Case {
      { Region AirInf ; Jacobian VolSphShell {rInt, rExt, Cx, Cy, Cz} ; }
      { Region All ; Jacobian Vol ; }
    }
  }
}

Integration {
  { Name Int ;
    Case { { Type Gauss ;
             Case { { GeoElement Triangle    ; NumberOfPoints  4 ; }
                    { GeoElement Quadrangle  ; NumberOfPoints  4 ; }
            }
      }
    }
  }
}

Formulation {
  { Name Magnetostatics_a_2D; Type FemEquation;
    Quantity {
      { Name a  ; Type Local; NameOfSpace Hcurl_a_Mag_2D; }
      { Name js_pos; Type Local; NameOfSpace Hregion_j_Mag_pos; }
      { Name js_neg; Type Local; NameOfSpace Hregion_j_Mag_neg; }
    }
    Equation {
      // Bilinear term: curl(nu curl a)
      // nu[{d a}] passes the B-field to the reluctivity function
      // For linear materials: nu ignores the argument and returns constant
      // For nonlinear: nu uses {d a} to interpolate on the B-H curve
      Integral { [ nu[{d a}] * Dof{d a} , {d a} ];
        In Vol_Mag; Jacobian Vol; Integration Int; }

      // Newton-Raphson Jacobian term for nonlinear materials
      // JacNL adds the derivative contribution for faster convergence
      If(Flag_NL)
        Galerkin { JacNL [ dhdb_NL[{d a}] * Dof{d a} , {d a} ];
          In DomainNL; Jacobian Vol; Integration Int; }
      EndIf

      // Source terms: positive and negative windings
      Integral { [ -Dof{js_pos} , {a} ];
        In Vol_S_Mag_pos; Jacobian Vol; Integration Int; }
      Integral { [ -Dof{js_neg} , {a} ];
        In Vol_S_Mag_neg; Jacobian Vol; Integration Int; }
    }
  }
}

PostProcessing {
  { Name MagSta_a_2D; NameOfFormulation Magnetostatics_a_2D;
    Quantity {
      { Name a;
        Value {
          Term { [ {a} ]; In Dom_Hcurl_a_Mag_2D; Jacobian Vol; }
        }
      }
      { Name az;
        Value {
          Term { [ CompZ[{a}] ]; In Dom_Hcurl_a_Mag_2D; Jacobian Vol; }
        }
      }
      { Name b;
        Value {
          Term { [ {d a} ]; In Dom_Hcurl_a_Mag_2D; Jacobian Vol; }
        }
      }
      { Name h;
        Value {
          Term { [ nu[{d a}] * {d a} ]; In Dom_Hcurl_a_Mag_2D; Jacobian Vol; }
        }
      }
      { Name norm_b;
        Value {
          Term { [ Norm[{d a}] ]; In Dom_Hcurl_a_Mag_2D; Jacobian Vol; }
        }
      }
      { Name norm_h;
        Value {
          Term { [ Norm[nu[{d a}] * {d a}] ]; In Dom_Hcurl_a_Mag_2D; Jacobian Vol; }
        }
      }
      { Name js_pos;
        Value {
          Term { [ {js_pos} ]; In Vol_S_Mag_pos; Jacobian Vol; }
        }
      }
      { Name js_neg;
        Value {
          Term { [ {js_neg} ]; In Vol_S_Mag_neg; Jacobian Vol; }
        }
      }
      // Region ID for ParaView filtering (Air=0, Core=1, Winding=2, AirInf=3)
      { Name region_id;
        Value {
          Term { [ 0 ]; In Air; Jacobian Vol; }
          Term { [ 1 ]; In Core; Jacobian Vol; }
          Term { [ 2 ]; In Vol_S_Mag; Jacobian Vol; }
          Term { [ 3 ]; In AirInf; Jacobian Vol; }
        }
      }

      // *** DC JOULE LOSSES (stranded windings) ***
      // Power density: P = (1/sigma) * |J|^2 = rho * |js|^2 [W/m^3]
      { Name joule_dc_density;
        Value {
          Term { [ SquNorm[{js_pos}] / sigma[] ]; In Vol_S_Mag_pos; Jacobian Vol; }
          Term { [ SquNorm[{js_neg}] / sigma[] ]; In Vol_S_Mag_neg; Jacobian Vol; }
        }
      }

      // Total DC Joule losses [W] = integral of power density * SymmetryFactor * Lz
      // SymmetryFactor = 1 for full model, 2 for half model (accounts for the other half)
      { Name JouleLosses_DC;
        Value {
          Integral { [ SymmetryFactor * Lz * SquNorm[{js_pos}] / sigma[] ];
            In Vol_S_Mag_pos; Jacobian Vol; Integration Int; }
          Integral { [ SymmetryFactor * Lz * SquNorm[{js_neg}] / sigma[] ];
            In Vol_S_Mag_neg; Jacobian Vol; Integration Int; }
        }
      }
    }
  }
}

PostOperation {
  { Name Map_a; NameOfPostProcessing MagSta_a_2D;
    Operation {
      Print[ a, OnElementsOf Dom_Hcurl_a_Mag_2D, File "results_pos/a.pos" ];
      Print[ az, OnElementsOf Dom_Hcurl_a_Mag_2D, File "results_pos/az.pos" ];
      Print[ b, OnElementsOf Dom_Hcurl_a_Mag_2D, File "results_pos/b.pos" ];
      Print[ h, OnElementsOf Dom_Hcurl_a_Mag_2D, File "results_pos/h.pos" ];
      Print[ norm_b, OnElementsOf Dom_Hcurl_a_Mag_2D, File "results_pos/norm_b.pos" ];
      Print[ norm_h, OnElementsOf Dom_Hcurl_a_Mag_2D, File "results_pos/norm_h.pos" ];
      Print[ js_pos, OnElementsOf Vol_S_Mag_pos, File "results_pos/js_pos.pos" ];
      Print[ js_neg, OnElementsOf Vol_S_Mag_neg, File "results_pos/js_neg.pos" ];
      Print[ region_id, OnElementsOf Dom_Hcurl_a_Mag_2D, File "results_pos/region_id.pos" ];
      // B_gap at airgap center (0,0,0) - direct output for easy parsing
      Print[ norm_b, OnPoint {0,0,0}, Format SimpleTable, File "B_gap.dat" ];
      // DC Joule losses (I²R loss with uniform current density)
      Print[ JouleLosses_DC[Vol_S_Mag], OnGlobal, Format SimpleTable, File "joule_dc.dat" ];
    }
  }
}
