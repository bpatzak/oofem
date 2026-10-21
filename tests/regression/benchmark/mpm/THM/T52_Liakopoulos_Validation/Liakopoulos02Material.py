import os
import oofempy
import math


class MyMaterial:
    def __init__(self):
        # =====================================================================
        # PRESERVED ISOTHERMAL LIAKOPOULOS PARAMETERS
        # =====================================================================
        self.E = 1.3e6       # Young's modulus [Pa]
        self.nu = 0.3        # Poisson's ratio
        self.rho_w = 1000.0  # Density of water [kg/m^3] (Fluid #1)
        self.rho_a = 1.2     # Density of air [kg/m^3] (Fluid #2)
        self.g = 9.81        # Gravitational acceleration [m/s^2]
        self.k = 4.5e-13     # Intrinsic permeability of sand skeleton [m^2]
        self.mu_w = 1.0e-3   # Dynamic viscosity of water [Pa·s]
        self.mu_a = 1.8e-5   # Dynamic viscosity of air [Pa·s]
        self._lambda = 3.0   # Pore size distribution index for van Genuchten model
        self.n = 0.2975      # Initial porosity of the porous medium
        self.K_w = 2.0e9     # Bulk modulus (compressibility) of water [Pa]
        self.K_a = 0.1e6     # Bulk modulus (compressibility) of air [Pa]
        self.K_s = 1.0e12    # Bulk modulus of solid grains [Pa]
        self.alpha = 1.0     # Biot's coefficient (1.0 implies incompressible grains)

        # Numerical safeguard to protect relative permeability from hitting absolute zero
        self.k_ij_min = 1.e-3  

        # =====================================================================
        # NEW NON-ISOTHERMAL / THERMAL PARAMETERS
        # =====================================================================
        self.beta_s = 1.0e-5  # Linear thermal expansion coefficient of solid skeleton [1/K]
        self.beta_w = 2.1e-4  # Volumetric thermal expansion coefficient of water [1/K]
        self.beta_a = 3.4e-3  # Volumetric thermal expansion coefficient of air [1/K]
        
        self.rho_s = 2650.0   # Solid skeleton grain mass density [kg/m^3]
        self.Cp_s = 800.0     # Specific heat capacity of solid skeleton grains [J/(kg·K)]
        self.Cp_w = 4184.0    # Specific heat capacity of liquid water [J/(kg·K)]
        self.Cp_a = 1005.0    # Specific heat capacity of gas phase air [J/(kg·K)]
        
        self.lambda_eff_val = 1.5  # Bulk mixture effective thermal conductivity [W/(m·K)]

    def hasMaterialModeCapability(self, mode):
        # Return true for supported material modes (Standard 3D continuum baseline)
        return mode == oofempy.MaterialMode._3dMat

    def giveCharacteristicMatrix(self, mode, gp, tStep, stateDict, tempStateDict):
        # =====================================================================
        # SOLID MECHANICS AND HYDRAULICS MATRIX HOOKS (MDer 0 to 37)
        # =====================================================================
        if (mode == oofempy.MatResponseMode.TangentStiffness or mode == oofempy.MatResponseMode.SecantStiffness):
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.E  # For a simple 1D case, stiffness is just E
            return ans

        elif mode == oofempy.MatResponseMode.EffectiveStressParameter_1:  # Bishop's Parameter for fluid 1 (water)
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = Sw  # Example value for effective stress (Bishop) parameter
            return ans

        elif mode == oofempy.MatResponseMode.EffectiveStressParameter_2:  # Bishop's Parameter for fluid 2 (air)
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = Sa
            return ans

        elif mode == oofempy.MatResponseMode.Permeability:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            T_val = tempStateDict["T"] # Fetch local absolute temperature
            
            # 1. Temperature-dependent properties
            rho_w_T = self.rho_w * (1.0 - self.beta_w * (T_val - 293.15))
            mu_w_T = 2.1e-6 * math.exp(1808.5 / T_val)
            
            # 2. Relative permeability (Smoothed)
            k_rw = 1.0 - 2.207 * (1 - Sw)**1.0121
            k_rw = k_rw + self.k_ij_min  
            
            ans = oofempy.FloatMatrix(1, 1)
            # 3. Assemble temperature-dependent mobility
            ans[0, 0] = self.k / mu_w_T * k_rw  
            return ans

        elif mode == oofempy.MatResponseMode.Permeability_2:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            T_val = tempStateDict["T"]
            
            # 1. Temperature-dependent properties
            rho_a_T = self.rho_a * (1.0 - self.beta_a * (T_val - 293.15))
            # Air viscosity variation is minor compared to water, safe to keep constant or add Sutherland's law
            
            # 2. Relative permeability (Smoothed)
            k_ra = ((1 - Sw)**2) * (1 - Sw**((2 + 3 * self._lambda) / self._lambda))
            k_ra = k_ra + self.k_ij_min
            
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k / self.mu_a * k_ra  
            return ans
        
        #elif mode == oofempy.MatResponseMode.Permeability:  # total effective mobility of a fluid phase #1 (water)
        #    Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
        #    k_rw = 1.0 - 2.207 * (1 - Sw)**1.0121
        #    k_rw = max(k_rw, self.k_ij_min)  # Ensure relative permeability is not too small
        #    ans = oofempy.FloatMatrix(1, 1)
        #    ans[0, 0] = self.rho_w * self.k / self.mu_w * k_rw  # Combined Darcy mobility value
        #    return ans

        #elif mode == oofempy.MatResponseMode.Permeability_2:  # total effective mobility of a fluid phase #2 (air)
        #    Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
        #    k_ra = ((1 - Sw)**2) * (1 - Sw**((2 + 3 * self._lambda) / self._lambda))
        #    k_ra = max(k_ra, self.k_ij_min)
        #    ans = oofempy.FloatMatrix(1, 1)
        #    ans[0, 0] = self.rho_a * self.k / self.mu_a * k_ra  # Combined Darcy mobility value
        #    return ans

        elif mode == oofempy.MatResponseMode.CompressibilityCoefficient_11: 
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            Cc = abs(-0.10152 * 2.4279 * ((pc / (self.rho_w * self.g))**1.4279) * (1 / (self.rho_w * self.g)))
            
            # Add a constant 1.0e-6 baseline directly to the physical formulation
            cww = ((self.alpha - self.n) / self.K_s) * Sw**2 + (self.n / self.K_w) * Sw + self.n * Cc + 1.0e-6
            
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = cww  
            return ans

        elif mode == oofempy.MatResponseMode.CompressibilityCoefficient_22:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            Cc = abs(-0.10152 * 2.4279 * ((pc / (self.rho_w * self.g))**1.4279) * (1 / (self.rho_w * self.g)))
            
            # The baseline_air_capacity was inside the K_a term, move it to the global level
            # Add a constant 1.0e-6 baseline directly to the physical formulation
            caa = ((self.alpha - self.n) / self.K_s) * Sa**2 + (self.n / self.K_a) * Sa + self.n * Cc + 1.0e-6
            
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = caa  
            return ans
        
        #elif mode == oofempy.MatResponseMode.CompressibilityCoefficient_22:  # compressibility coefficient of fluid phase #2 (air)
        #    Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
        #    # Define the Dummy Air bound to stabilize solver when gas content approaches zero
        #    #dummy_Sa = 1.0e-4  # 0.01% residual air bubbles
        #    dummy_Sa = 1.0e-2
        #    # Create an effective air saturation just for compressibility
        #    Sa_eff = Sa if Sa >= dummy_Sa else dummy_Sa
        #    Cc = abs(-0.10152 * 2.4279 * ((pc / (self.rho_w * self.g))**1.4279) * (1 / (self.rho_w * self.g)))
        #    caa = ((self.alpha - self.n) / self.K_s) * Sa**2 + (self.n / self.K_a) * Sa_eff + self.n * Cc
        #    ans = oofempy.FloatMatrix(1, 1)
        #    ans[0, 0] = caa  # Standard fluid 2 auto-storage capacity
        #    return ans

        elif (mode == oofempy.MatResponseMode.CompressibilityCoefficient_12) or (mode == oofempy.MatResponseMode.CompressibilityCoefficient_21):  # cross-compressibility coefficient between fluid phases
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            Cc = abs(-0.10152 * 2.4279 * ((pc / (self.rho_w * self.g))**1.4279) * (1 / (self.rho_w * self.g)))
            cwa = ((self.alpha - self.n) / self.K_s) * Sw * Sa - self.n * Cc
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = cwa  # Fluid cross-coupling storage matrix entry
            return ans

        # =====================================================================
        # NEW THERMAL EXPANSION, STORAGE, AND CONDUCTION HOOKS (MDer 41 to 45)
        # =====================================================================
        elif mode == 41:  # MDer 41: Solid Skeleton Thermal Coupling Vector (D * m * beta_s)
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.E * self.beta_s  # Structural stress vector projection for 1D column
            return ans
            
        elif mode == 42:  # MDer 42: Fluid 1 (water) Thermal Expansion Storage (C1T)
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            # Combines the thermal dilation of the solid grains against the fluid expansion
            c1T = -((self.alpha - self.n) / self.K_s) * Sw * self.beta_s + self.n * Sw * self.beta_w
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = c1T
            return ans
            
        elif mode == 43:  # MDer 43: Fluid 2 (air) Thermal Expansion Storage (C2T)
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            # Tracks thermal expansion of gas phase inside changing saturation volumes
            c2T = -((self.alpha - self.n) / self.K_s) * Sa * self.beta_s + self.n * Sa * self.beta_a
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = c2T
            return ans
            
        elif mode == 44:  # MDer 44: Bulk Mixture Volumetric Heat Capacity (rho*Cp)_mix
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            # Volume-averaged thermal mass of the complete multiphase medium (Solid + Water + Air)
            rho_cp_mix = ((1.0 - self.n) * self.rho_s * self.Cp_s + 
                          self.n * Sw * self.rho_w * self.Cp_w + 
                          self.n * Sa * self.rho_a * self.Cp_a)
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = rho_cp_mix
            return ans
            
        elif mode == 45:  # MDer 45: Effective Thermal Conductivity Tensor (lambda_eff)
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.lambda_eff_val  # Scalar value mapping isotropic 1D bulk heat conduction
            return ans
        
        elif mode == 50:  # STIFFENED LHS Air Capacity (Numerical Shock Absorber)
            ans = oofempy.FloatMatrix(1, 1)
            # 1. Fetch the exact true physical storage
            caa_true = self.giveCharacteristicMatrix(oofempy.MatResponseMode.CompressibilityCoefficient_22, gp, tStep, stateDict, tempStateDict)[0, 0]
            # 2. Add an artificial algorithmic stiffness to prevent Picard overshoot
            ans[0, 0] = caa_true + 1.0e-6 
            return ans

        elif mode == 51:  # STIFFENED LHS Water Capacity (Numerical Shock Absorber)
            ans = oofempy.FloatMatrix(1, 1)
            # 1. Fetch the exact true physical storage
            cww_true = self.giveCharacteristicMatrix(oofempy.MatResponseMode.CompressibilityCoefficient_11, gp, tStep, stateDict, tempStateDict)[0, 0]
            # 2. Add an artificial algorithmic stiffness to prevent Picard overshoot
            ans[0, 0] = cww_true + 1.0e-6
            return ans
            
        else:
            raise ValueError("Unsupported material response mode: {}".format(mode))

    def giveStateVariableIDs(self, mmode):
        # Layout of the generalized state pushed to updateTempState, in packing order:
        # strain, fluid #1 pressure, fluid #2 pressure, temperature
        return [(oofempy.FieldType.FT_Displacements, oofempy.StateOperator.SO_SymmetricGradient),
                (oofempy.FieldType.FT_Pressure, oofempy.StateOperator.SO_Value),
                (oofempy.FieldType.FT_Pressure2, oofempy.StateOperator.SO_Value),
                (oofempy.FieldType.FT_Temperature, oofempy.StateOperator.SO_Value)]

    def updateTempState(self, stateVector, gp, tStep, stateDict, tempStateDict):
        # Called once per integration point and iteration, before any query:
        # decompose the state and do all the constitutive work here, caching the results
        strain = stateVector[0]
        p1 = stateVector[1]
        p2 = stateVector[2]
        T = stateVector[3]
        Sw, Sa, pc = self.getSaturations(p1, p2)
        tempStateDict["strain"] = strain
        tempStateDict["p1"] = p1
        tempStateDict["p2"] = p2
        tempStateDict["T"] = T
        tempStateDict["Sw"] = Sw
        tempStateDict["Sa"] = Sa
        tempStateDict["pc"] = pc
        tempStateDict["stress"] = self.computeStress(strain, T)

    def computeStress(self, strain, T):
        # Thermo-elastic effective stress, with the thermal strain measured from the 293.15 K strain-free state
        dT = T - 293.15
        return (strain - self.beta_s * dT) * self.E

    def giveCharacteristicVector(self, mode, gp, tStep, stateDict, tempStateDict):
        # Pure read of the state cached by updateTempState
        if mode == oofempy.MatResponseMode.Stress:
            stress = oofempy.FloatArray(1)
            stress[0] = tempStateDict["stress"]
            return stress
        else:
            ans = oofempy.FloatArray(1)
            ans[0] = 1.0
            return ans

    def giveCharacteristicValue(self, mode, gp, tStep, stateDict, tempStateDict):
        # Mass density evaluation hooks
        if mode == oofempy.MatResponseMode.MassDensity_1:  # mass density of fluid phase #1 (water)
            return self.rho_w
        elif mode == oofempy.MatResponseMode.MassDensity_2:  # mass density of fluid phase #2 (air)
            return self.rho_a
            
        # =====================================================================
        # NEW SCALAR MATERIAL PROPERTY COUPLING HOOKS (MProp 46 to 48)
        # =====================================================================
        elif mode == 46:  # MProp 46: Internal Curing Heat Generation Rate / Source (QR)
            return 0.0    # Kept flat at zero for Phase 1 regression verification
            
        elif mode == 47:  # MProp 47: Volumetric heat capacity of fluid 1 (rho_1 * Cp_1)
            T_val = tempStateDict["T"]
            rho_w_T = self.rho_w * (1.0 - self.beta_w * (T_val - 293.15))
            return rho_w_T * self.Cp_w
            
        elif mode == 48:  # MProp 48: Volumetric heat capacity of fluid 2 (rho_2 * Cp_2)
            T_val = tempStateDict["T"]
            rho_a_T = self.rho_a * (1.0 - self.beta_a * (T_val - 293.15))
            return rho_a_T * self.Cp_a
            
        else:
            raise ValueError("Unsupported material response mode: {}".format(mode))
        
    def getSaturations(self, pw, pa):
        # Preserved van Genuchten / Liakopoulos retention calculation mechanics
        # ---------------------------------------------------------------
        # SMOOTH CAPILLARY MAXIMUM (Removes the C^1 ping-pong kink)
        # ---------------------------------------------------------------
        diff = pa - pw
        epsilon = 1.0  # Smoothing radius of 1.0 Pascal
        
        # Analytic smooth maximum function replaces: max(pa - pw, 0.0)
        pc = 0.5 * (diff + (diff**2 + epsilon)**0.5)

        Sw = 1.0 - 0.10152 * (pc / (self.rho_w * self.g)) ** 2.4279 
        
        # Sw is now naturally bounded by the smooth pc curve, 
        # but we keep the clamp as an absolute numerical safety net.
        Sw = max(0.0, min(1.0, Sw)) 
        Sa = 1.0 - Sw 
        
        return Sw, Sa, pc
    
    #def getSaturations(self, pw, pa):
    #    # Preserved van Genuchten / Liakopoulos retention calculation mechanics
    #    if pw is None:
    #        pc = 0.0
    #        Sw = 1.0
    #        Sa = 0.0
    #        return Sw, Sa, pc
    #    else:
    #        pc = max(pa - pw, 0.0)  # Calculate capillary pressure difference
    #        Sw = 1.0 - 0.10152 * (pc / (self.rho_w * self.g)) ** 2.4279 # water saturation (fluid #1)
    #        Sw = max(0.0, min(1.0, Sw)) # Ensure saturation bounds do not violate physics [0, 1]
    #        Sa = 1.0 - Sw # Air saturation is the complete complement of the fluid volume fraction
    #        return Sw, Sa, pc

    def printOutputAt(self, fd, tstep, stateDict):
        # Custom output processing function to dump active convergence history steps
        pw = stateDict.get("p1", 0.0)
        pa = stateDict.get("p2", 0.0)
        T = stateDict.get("T", 293.15)
        stress = stateDict.get("stress", 0.0)
        strain = stateDict.get("strain", 0.0)
        Sw, Sa, pc = self.getSaturations(pw, pa)
        with os.fdopen(fd, 'w', closefd=False) as f:
            f.write("strain: {:8.3e}, stress: {:8.3e}, p1: {:.3f}, p2: {:.3f}, T: {:.3f}, Sw: {:.3f}, Sa: {:.3f}, pc: {:.3f}\n".format(strain, stress, pw, pa, T, Sw, Sa, pc))


# Object Instantiation mapping onto OOFEM execution runtime call expectations
Liakopoulos02Material = MyMaterial()