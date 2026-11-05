import os
from turtle import mode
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

        self.k_ij_min = 1.e-3  

        # =====================================================================
        # NEW NON-ISOTHERMAL / THERMAL PARAMETERS
        # =====================================================================
        self.beta_s = 1.0e-5  
        self.beta_w = 2.1e-4  
        self.beta_a = 3.4e-3  
        
        self.rho_s = 2650.0   
        self.Cp_s = 800.0     
        self.Cp_w = 4184.0    
        self.Cp_a = 1005.0    
        
        self.lambda_eff_val = 1.5  

    def hasMaterialModeCapability(self, mode):
        return mode == oofempy.MaterialMode._3dMat

    def giveCharacteristicMatrix(self, mode, gp, tStep, stateDict, tempStateDict):
        if (mode == oofempy.MatResponseMode.TangentStiffness or mode == oofempy.MatResponseMode.SecantStiffness):
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.E 
            return ans

        elif mode == oofempy.MatResponseMode.EffectiveStressParameter_1: 
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = Sw  
            return ans

        elif mode == oofempy.MatResponseMode.EffectiveStressParameter_2:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = Sa
            return ans

        elif mode == oofempy.MatResponseMode.Permeability:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            T_val = tempStateDict["T"] 
            
            rho_w_T = self.rho_w * (1.0 - self.beta_w * (T_val - 293.15))
            mu_w_T = 2.1e-6 * math.exp(1808.5 / T_val)
            
            k_rw = 1.0 - 2.207 * (1 - Sw)**1.0121
            k_rw = k_rw + self.k_ij_min  
            
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k / mu_w_T * k_rw  
            return ans

        elif mode == oofempy.MatResponseMode.Permeability_2:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            T_val = tempStateDict["T"]
            
            rho_a_T = self.rho_a * (1.0 - self.beta_a * (T_val - 293.15))
            
            k_ra = ((1 - Sw)**2) * (1 - Sw**((2 + 3 * self._lambda) / self._lambda))
            k_ra = k_ra + self.k_ij_min
            
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k / self.mu_a * k_ra  
            return ans

        elif mode == oofempy.MatResponseMode.CompressibilityCoefficient_11: 
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            Cc = abs(-0.10152 * 2.4279 * ((pc / (self.rho_w * self.g))**1.4279) * (1 / (self.rho_w * self.g)))
            
            cww = ((self.alpha - self.n) / self.K_s) * Sw**2 + (self.n / self.K_w) * Sw + self.n * Cc + 1.0e-6
            
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = cww  
            return ans

        elif mode == oofempy.MatResponseMode.CompressibilityCoefficient_22:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            Cc = abs(-0.10152 * 2.4279 * ((pc / (self.rho_w * self.g))**1.4279) * (1 / (self.rho_w * self.g)))
            
            caa = ((self.alpha - self.n) / self.K_s) * Sa**2 + (self.n / self.K_a) * Sa + self.n * Cc + 1.0e-6
            
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = caa  
            return ans

        elif (mode == oofempy.MatResponseMode.CompressibilityCoefficient_12) or (mode == oofempy.MatResponseMode.CompressibilityCoefficient_21): 
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            Cc = abs(-0.10152 * 2.4279 * ((pc / (self.rho_w * self.g))**1.4279) * (1 / (self.rho_w * self.g)))
            cwa = ((self.alpha - self.n) / self.K_s) * Sw * Sa - self.n * Cc
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = cwa 
            return ans

        elif mode == 41: 
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.E * self.beta_s  
            return ans
            
        elif mode == 42:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            c1T = -((self.alpha - self.n) / self.K_s) * Sw * self.beta_s + self.n * Sw * self.beta_w
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = c1T
            return ans
            
        elif mode == 43:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            c2T = -((self.alpha - self.n) / self.K_s) * Sa * self.beta_s + self.n * Sa * self.beta_a
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = c2T
            return ans
            
        elif mode == 44:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            rho_cp_mix = ((1.0 - self.n) * self.rho_s * self.Cp_s + 
                          self.n * Sw * self.rho_w * self.Cp_w + 
                          self.n * Sa * self.rho_a * self.Cp_a)
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = rho_cp_mix
            return ans
            
        elif mode == 45:  
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.lambda_eff_val  
            return ans
        
        elif mode == 50:  
            ans = oofempy.FloatMatrix(1, 1)
            caa_true = self.giveCharacteristicMatrix(oofempy.MatResponseMode.CompressibilityCoefficient_22, gp, tStep, stateDict, tempStateDict)[0, 0]
            ans[0, 0] = caa_true + 1.0e-6 
            return ans

        elif mode == 51:  
            ans = oofempy.FloatMatrix(1, 1)
            cww_true = self.giveCharacteristicMatrix(oofempy.MatResponseMode.CompressibilityCoefficient_11, gp, tStep, stateDict, tempStateDict)[0, 0]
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
        if mode == oofempy.MatResponseMode.MassDensity_1:  
            return self.rho_w
        elif mode == oofempy.MatResponseMode.MassDensity_2: 
            return self.rho_a
            
        elif mode == 46:  
            return 0.0    
            
        elif mode == 47:  
            T_val = tempStateDict["T"]
            rho_w_T = self.rho_w * (1.0 - self.beta_w * (T_val - 293.15))
            return rho_w_T * self.Cp_w
            
        elif mode == 48:  
            T_val = tempStateDict["T"]
            rho_a_T = self.rho_a * (1.0 - self.beta_a * (T_val - 293.15))
            return rho_a_T * self.Cp_a
            
        else:
            raise ValueError("Unsupported material response mode: {}".format(mode))
        
    def getSaturations(self, pw, pa):
        diff = pa - pw
        epsilon = 1.0  
        pc = 0.5 * (diff + (diff**2 + epsilon)**0.5)
        Sw = 1.0 - 0.10152 * (pc / (self.rho_w * self.g)) ** 2.4279 
        Sw = max(0.0, min(1.0, Sw)) 
        Sa = 1.0 - Sw 
        return Sw, Sa, pc

    def printOutputAt(self, fd, tstep, stateDict):
        pw = stateDict.get("p1", 0.0)
        pa = stateDict.get("p2", 0.0)
        T = stateDict.get("T", 293.15)
        stress = stateDict.get("stress", 0.0)
        strain = stateDict.get("strain", 0.0)
        Sw, Sa, pc = self.getSaturations(pw, pa)
        with os.fdopen(fd, 'w', closefd=False) as f:
            f.write("strain: {:8.3e}, stress: {:8.3e}, p1: {:.3f}, p2: {:.3f}, T: {:.3f}, Sw: {:.3f}, Sa: {:.3f}, pc: {:.3f}\n".format(strain, stress, pw, pa, T, Sw, Sa, pc))


# =============================================================================
# BENCHMARK OVERRIDE CLASS
# =============================================================================
import oofempy

class AboustitMaterial(MyMaterial):
    def __init__(self):
        super().__init__()

        # 1. 1D CONSTRAINED (OEDOMETRIC) MECHANICAL PARAMETERS
        self.E = 12857.14e6       
        self.nu = 0.4             
        self.alpha_T = 0.7e-6     
        
        # 2. FLUID THERMAL EXPANSION
        self.beta_w = 0.0         
        self.beta_a = 0.0         
        self.beta_s = 0.9e-6

        # =====================================================================
        # 3. HYDRAULIC PARAMETERS 
        # =====================================================================
        # EXACT Aboustit 1985 Ratio: forces cv / alpha = 20 (cv = 0.10 m^2/s)
        self.k = 3.63e-15  # volumetric Darcy mobility k/mu_w: c_v = k/mu_w * M_c = 0.10 m^2/s
        self.n = 0.3

        # 4. RIGID LIMITS 
        self.alpha = 1.0          
        self.K_w = 1.0e15         
        self.K_s = 1.0e15         

        # 5. THERMAL TRANSPORT 
        self.lambda_eff_val = 1.5 
        self.rho_w = 1000.0       
        self.Cp_w = 0.3        
        self.rho_s = 2500.0       
        self.Cp_s = 0.12       

    def computeStress(self, strain, T):
        dT = T - 293.15
        return strain * self.E - self.E * self.alpha_T * dT

    def giveCharacteristicMatrix(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode) 
        
        # 1. Thermal Stress Tangent 
        if mode_int == 41:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.E * self.alpha_T 
            return ans

        # 2. FLUID SQUEEZE RESTORED 
        elif mode_int == 42 or mode_int == 38:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = -self.beta_s 
            return ans
            
        elif mode_int == 43 or mode_int == 39:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = 0.0 
            return ans

        # 3. Biot's Coupling 
        elif mode_int == 31:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.alpha
            return ans
            
        elif mode_int == 32:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = 0.0
            return ans

        # 4. Strict Fluid Incompressibility 
        elif mode_int == 33 or mode_int == 36:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = 1.0e-13
            return ans

        # 5. Constant Permeabilities 
        elif mode_int == 19:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k / 1.0e-3
            return ans
            
        elif mode_int == 37:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k / self.mu_a * getattr(self, 'k_ij_min', 1.0e-3)
            return ans
            
        # 6. Heat Capacity Matrix 
        elif mode_int == 44:
            rho_cp_mix = ((1.0 - self.n) * self.rho_s * self.Cp_s + 
                          self.n * 1.0 * self.rho_w * self.Cp_w) 
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = rho_cp_mix
            return ans
            
        # 7. Thermal Conductivity 
        elif mode_int == 45:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.lambda_eff_val
            return ans
            
        return super().giveCharacteristicMatrix(mode, gp, tStep, stateDict, tempStateDict)

    def giveCharacteristicValue(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode)
        
        if mode_int == 38:    
            return 0.0
        elif mode_int == 39:  
            return 0.0
            
        # =====================================================================
        # 8. DISABLE CONVECTIVE HEAT TRANSPORT (Mode 47)
        # =====================================================================
        # Returning 0.0 prevents the fast-moving fluid from carrying heat.
        # This matches the analytical assumption of purely conductive heat transfer.
        elif mode_int == 47:  
            return 0.0
            
        elif mode_int == 48:  
            return 0.0
            
        return super().giveCharacteristicValue(mode, gp, tStep, stateDict, tempStateDict)

    def getSaturations(self, pw, pa):
        return 1.0, 0.0, 0.0

# =============================================================================
# TASK 5.3 VALIDATION OVERRIDE CLASS (PURE DIFFUSION)
# =============================================================================

class Task53DiffusionMaterial(AboustitMaterial):
    def __init__(self):
        super().__init__()
        
        # Effective Fickian diffusion coefficients for validation [m^2/s]
        self.D1 = 1.0e-3  # Water
        self.D2 = 1.0e-3  # Ethanol

    def giveCharacteristicMatrix(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode)
        
        # ---------------------------------------------------------------------
        # Mode 60: Solvent bulk storage capacity (n * Sw)
        # ---------------------------------------------------------------------
        if mode_int == 60:
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.n * Sw
            return ans
            
# ---------------------------------------------------------------------
        # Mode 61: Effective porous diffusion coefficient D1 (Water)
        # ---------------------------------------------------------------------
        elif mode_int == 61:
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            # The matrix must include the physical pore volume multiplier (n * Sw)
            ans[0, 0] = self.n * Sw * self.D1
            return ans
            
        # ---------------------------------------------------------------------
        # Mode 62: Effective porous diffusion coefficient D2 (Ethanol)
        # ---------------------------------------------------------------------
        elif mode_int == 62:
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            # The matrix must include the physical pore volume multiplier (n * Sw)
            ans[0, 0] = self.n * Sw * self.D2
            return ans
                    
        # Fallback to parent THM behavior for modes 1-59
        return super().giveCharacteristicMatrix(mode, gp, tStep, stateDict, tempStateDict)

    def giveCharacteristicValue(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode)
        
        # ---------------------------------------------------------------------
        # Mode 63: Mass generation rate R1 (Water)
        # ---------------------------------------------------------------------
        if mode_int == 63:
            # Enforce 0.0 for pure diffusion/advection tracking without reaction
            return 0.0 
            
        # ---------------------------------------------------------------------
        # Mode 64: Mass generation rate R2 (Ethanol)
        # ---------------------------------------------------------------------
        elif mode_int == 64:
            # Enforce 0.0 for pure diffusion/advection tracking without reaction
            return 0.0 
            
        # Fallback to parent THM behavior for modes 1-59
        return super().giveCharacteristicValue(mode, gp, tStep, stateDict, tempStateDict)

    def giveStateVariableIDs(self, mmode):
        # Extends the parent layout by the fluid #1 pressure gradient, used for the Péclet check
        return super().giveStateVariableIDs(mmode) + [(oofempy.FieldType.FT_Pressure, oofempy.StateOperator.SO_Gradient)]

    def updateTempState(self, stateVector, gp, tStep, stateDict, tempStateDict):
        # 1. Delegate to the parent class to cache the standard thermo-elastic state
        super().updateTempState(stateVector, gp, tStep, stateDict, tempStateDict)

        # 2. Use the pressure gradient block of the state to perform the Péclet check
        grad_p1 = stateVector[4]
        Sw = tempStateDict["Sw"]

        h=gp.giveElement().computeMeanSize(); # characteristic element size

        # Calculate the local Darcy velocity (ignoring gravity as per the Aboustit setup)
        q_val = -(self.k / self.mu_w) * grad_p1

        # Calculate the bulk liquid volume fraction
        n_Sw = self.n * Sw

        # Evaluate the Element Péclet Number
        if n_Sw > 1.0e-6:  # Prevent division by zero in dry elements
            Pe = (abs(q_val) * h) / (2.0 * n_Sw * self.D1)

            # Trigger console warning if advection dominates
            if Pe > 1.0:
                time = tStep.giveTargetTime()
                print(f"WARNING [Time {time:.2f}]: Péclet stability limit exceeded (Pe = {Pe:.2f})!")

# =============================================================================
# TASK 5.3 VALIDATION OVERRIDE CLASS (REACTION KINETICS)
# =============================================================================

class Task53ReactionMaterial(Task53DiffusionMaterial):
    def __init__(self):
        super().__init__()
        # Inherits all the diffusion (D1, D2) and storage (n*Sw) logic 
        # from Task53DiffusionMaterial, so we don't have to rewrite it.

    def updateTempState(self, stateVector, gp, tStep, stateDict, tempStateDict):
        super().updateTempState(stateVector, gp, tStep, stateDict, tempStateDict)
        # The reaction advances from the equilibrated degree of conversion, once per push
        self.updateReactionKinetics(tStep, stateDict, tempStateDict)

    def updateReactionKinetics(self, tStep, stateDict, tempStateDict):
        dt = tStep.giveTimeIncrement()
        alpha_old = stateDict.get("alpha", 0.0)
        
        k1 = 1.0e-4 
        k2 = 1.0e-3 
        
        rate = (k1 + k2 * alpha_old) * (1.0 - alpha_old)
        alpha_new = alpha_old + rate * dt
        
        if alpha_new > 1.0:
            alpha_new = 1.0
            rate = 0.0
            
        tempStateDict["alpha"] = alpha_new
        tempStateDict["d_alpha_dt"] = rate
        return rate

    def giveCharacteristicValue(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode)
        
        if mode_int == 63:
            rate = tempStateDict["d_alpha_dt"]
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            bulk_resin_mass = self.n * Sw * self.rho_w
            
            f_water = 0.05
            R1 = rate * bulk_resin_mass * f_water
            return R1
            
        elif mode_int == 64:
            return 0.0 
            
        return super().giveCharacteristicValue(mode, gp, tStep, stateDict, tempStateDict)

# Add the new object instantiation at the bottom of the file
Task53ReactionMaterial01 = Task53ReactionMaterial()

# Object Instantiation mapping onto OOFEM execution runtime call expectations
Task53DiffusionMaterial01 = Task53DiffusionMaterial()
    
# Object Instantiation mapping onto OOFEM execution runtime call expectations
Liakopoulos02Material = MyMaterial()
AboustitMaterial01 = AboustitMaterial()