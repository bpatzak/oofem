import os

from numpy import double
import oofempy


class MyMaterial:
    def __init__(self):
        # We can store material parameters here
        self.E = 1.3e6   # Young's modulus [Pa]
        self.nu = 0.3   # Poisson's ratio
        self.rho_w = 1000.0  # Density of water [kg/m^3]
        self.rho_a = 1.2  # Density of air [kg/m^3]
        self.g = 9.81  # Gravitational acceleration [m/s^2]
        self.k = 4.5e-13  # Permeability of skeleton [m^2]
        self.mu_w = 1.0e-3  # Viscosity of water [Pa·s]
        self.mu_a = 1.8e-5  # Viscosity of air [Pa·s]
        self._lambda = 3.0 # pore size distribution index for van Genuchten model
        self.n = 0.2975 # porosity
        self.K_w = 2.0e9  # Compressibility of water [Pa]
        self.K_a = 0.1e6  # Compressibility of air [Pa]
        self.K_s = 1.0e12  # Compressibility of solid [Pa]
        self.alpha = 1.0

        self.k_ij_min = 1.e-5  # Minimum relative permeability to avoid numerical issues
        self.k_ra_min = 1.e-4  # Air mobility floor preventing capillary lockup near Sw = 1 (THM formulation, Liakopoulos benchmark)

    def hasMaterialModeCapability(self, mode):
        # Return true for supported material modes
        # e.g., 3D or PlaneStress
        return mode == oofempy.MaterialMode._3dMat

    def giveCharacteristicMatrix(self, mode, gp, tStep, stateDict, tempStateDict):
        # Depending on the MatResponseMode, compute and return the matrix
        # For simplicity, returning a zero matrix of size 6x6 for 3D stiffness
        if (mode == oofempy.MatResponseMode.TangentStiffness or mode == oofempy.MatResponseMode.SecantStiffness):
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.E  # For a simple 1D case, stiffness is just E
            return ans
        elif mode == oofempy.MatResponseMode.EffectiveStressParameter_1:  # Bishop’s Parameter for fluid 1 (water)
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = Sw  # Example value for effective stress (Bishop) parameter
            return ans
        elif mode == oofempy.MatResponseMode.EffectiveStressParameter_2:  # Bishop’s Parameter for fluid 2 (air)
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = Sa
            return ans
        elif mode == oofempy.MatResponseMode.Permeability:  # total effective mobility of a fluid phase #1 (water)
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            k_rw = 1.0 - 2.207*(1 - Sw)**1.0121
            k_rw = max(k_rw, self.k_ij_min)  # Ensure relative permeability is not too small
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k/self.mu_w*k_rw # Example permeability value
            return ans
        elif mode == oofempy.MatResponseMode.Permeability_2:  # total effective mobility of a fluid phase #2 (air)
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            k_ra = ((1 - Sw)**2)*(1 - Sw**((2+3*self._lambda)/self._lambda))
            k_ra = max(k_ra, self.k_ra_min)
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k/self.mu_a*k_ra # Example permeability value
            return ans
        elif mode == oofempy.MatResponseMode.CompressibilityCoefficient_11:  # compressibility coefficient of fluid phase #1 (water)
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            # Evaluate the absolute, positive capillary capacity
            Cc = abs(-0.10152 * 2.4279 * (( pc/(self.rho_w*self.g) )**1.4279) * (1/(self.rho_w*self.g)))
            cww = ((self.alpha-self.n)/self.K_s)*Sw**2+(self.n/self.K_w)*Sw+self.n*Cc
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = cww  # Example storage coefficient value
            return ans
        elif mode == oofempy.MatResponseMode.CompressibilityCoefficient_22:  # compressibility coefficient of fluid phase #2 (air)
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            # Define the Dummy Air bound
            dummy_Sa = 1.0e-4; # 0.01% residual air bubbles
            # Create an effective air saturation just for compressibility
            Sa_eff = Sa
            if (Sa_eff < dummy_Sa):
                Sa_eff = dummy_Sa
            Cc = abs(-0.10152 * 2.4279 * (( pc/(self.rho_w*self.g) )**1.4279) * (1/(self.rho_w*self.g)))
            caa = ((self.alpha-self.n)/self.K_s)*Sa**2+(self.n/self.K_a)*Sa_eff+self.n*Cc
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = caa  # Example storage coefficient value
            return ans
        elif (mode == oofempy.MatResponseMode.CompressibilityCoefficient_12) or (mode == oofempy.MatResponseMode.CompressibilityCoefficient_21):  # cross-compressibility coefficient between fluid phases
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            Cc = abs(-0.10152 * 2.4279 * (( pc/(self.rho_w*self.g) )**1.4279) * (1/(self.rho_w*self.g)))
            cwa = ((self.alpha-self.n)/self.K_s)*Sw*Sa-self.n*Cc
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = cwa  # Example storage coefficient value
            return ans
        else:
            raise ValueError("Unsupported material response mode: {}".format(mode))

    def giveStateVariableIDs(self, mmode):
        # Layout of the generalized state pushed to updateTempState, in packing order:
        # strain, water pressure (fluid #1), air pressure (fluid #2)
        return [(oofempy.FieldType.FT_Displacements, oofempy.StateOperator.SO_SymmetricGradient),
                (oofempy.FieldType.FT_Pressure, oofempy.StateOperator.SO_Value),
                (oofempy.FieldType.FT_Pressure2, oofempy.StateOperator.SO_Value)]

    def updateTempState(self, stateVector, gp, tStep, stateDict, tempStateDict):
        # Called once per integration point and iteration, before any query:
        # decompose the state and do all the constitutive work here, caching the results
        strain = stateVector[0]
        pw = stateVector[1]
        pa = stateVector[2]
        Sw, Sa, pc = self.getSaturations(pw, pa)
        tempStateDict["strain"] = strain
        tempStateDict["pw"] = pw
        tempStateDict["pa"] = pa
        tempStateDict["stress"] = strain*self.E  # Simple linear elastic stress = E * strain
        tempStateDict["Sw"] = Sw
        tempStateDict["Sa"] = Sa
        tempStateDict["pc"] = pc

    def giveCharacteristicVector(self, mode, gp, tStep, stateDict, tempStateDict):
        # Pure read of the state cached by updateTempState
        if mode == oofempy.MatResponseMode.Stress:
            stress = oofempy.FloatArray(1)
            stress[0] = tempStateDict["stress"]
            return stress
        else:
            ans = oofempy.FloatArray(1)
            ans[0]=1.0
            return ans

    def giveCharacteristicValue(self, mode, gp, tStep, stateDict, tempStateDict):
        # E.g., returning mass density
        if mode == oofempy.MatResponseMode.MassDensity_1:  # mass density of fluid phase #1 (water)
            return self.rho_w
        elif mode == oofempy.MatResponseMode.MassDensity_2:  # mass density of fluid phase #2 (air)
            return self.rho_a
        else:
            raise ValueError("Unsupported material response mode: {}".format(mode))
    
    def getSaturations (self, pw, pa):
        pc = max(pa - pw, 0.0)  # capillary pressure
        Sw = 1.0 - 0.10152 * (pc / (self.rho_w * self.g)) ** 2.4279 # water saturation (fluid #1)
        Sw = max(0.0, min(1.0, Sw)) # ensure Sw in 0,1
        Sa = 1.0 - Sw # air saturation (fluid #2)
        return Sw, Sa, pc

    def printOutputAt(self, fd, tstep, stateDict):
        # Custom output function to print material state variables at each time step
        pw = stateDict.get("pw", 0.0)
        pa = stateDict.get("pa", 0.0)
        stress = stateDict.get("stress", 0.0)
        strain = stateDict.get("strain", 0.0)
        Sw, Sa, pc = self.getSaturations(pw, pa)
        with os.fdopen(fd, 'w', closefd=False) as f:
            f.write("strain: {:8.3e}, stress: {:8.3e}, pw: {:.3f}, pa: {:.3f}, Sw: {:.3f}, Sa: {:.3f}, pc: {:.3f}\n".format(strain, stress, pw, pa, Sw, Sa, pc))



# Ensure the object instantiated is named as the objectName expected in the input record
Liakopoulos01Material = MyMaterial()
