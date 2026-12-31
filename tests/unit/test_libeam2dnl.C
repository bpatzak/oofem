/*
 *
 *                 #####    #####   ######  ######  ###   ###
 *               ##   ##  ##   ##  ##      ##      ## ### ##
 *              ##   ##  ##   ##  ####    ####    ##  #  ##
 *             ##   ##  ##   ##  ##      ##      ##     ##
 *            ##   ##  ##   ##  ##      ##      ##     ##
 *            #####    #####   ##      ######  ##     ##
 *
 *
 *             OOFEM : Object Oriented Finite Element Code
 *
 *               Copyright (C) 1993 - 2025   Borek Patzak
 *
 *
 *
 *       Czech Technical University, Faculty of Civil Engineering,
 *   Department of Structural Mechanics, 166 29 Prague, Czech Republic
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Lesser General Public
 *  License as published by the Free Software Foundation; either
 *  version 2.1 of the License, or (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
 *
 *  License along with this library; if not, write to the Free Software
 *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */


/*
 * Unit tests of LIBeam2dNL with nlgeo 1 (corotational): a rigid motion with a large rotation gives no internal
 * forces, and the tangent stiffness is the derivative of the internal forces (finite differences) at a deformed state
 * with a large rotation.
 */
#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "timestep.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "classfactory.h"
#include "oofemtxtdatareader.h"
#include "chartype.h"
#include "valuemodetype.h"
#include "util.h"

#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <system_error>

using namespace oofem;

namespace {
/// A model; its input and output files are removed with it (after the problem, which keeps them open).
struct Model {
    std::unique_ptr< EngngModel >problem;
    std::filesystem::path in, out;
    ~Model()
    {
        problem.reset();
        std::error_code ec;
        std::filesystem::remove(in, ec);
        std::filesystem::remove(out, ec);
    }
};

using Dofs = std::array< double, 6 >; // u1, w1, r_v1, u2, w2, r_v2 (global)

/**
 * The internal forces f and the tangent K of one libeam2dNL (nlgeo 1) from (0.3, 0.1) to (1.5, 0.8) with the given
 * nodal displacements prescribed (in the element axes of the DOFs, as the element gives them; f before K).
 */
void forcesAndTangent(const Dofs &d, FloatArray &f, FloatMatrix &K)
{
    std::ostringstream s;
    s.precision(17);
    s << "libeam2dnl\nLinearStatic nsteps 1\ndomain 2dBeam\nOutputManager\n"
      << "ndofman 2 nelem 1 ncrosssect 1 nmat 1 nbc 2 nic 0 nltf 1 nset 3\n"
      << "node 1 coords 3 0.3 0. 0.1\nnode 2 coords 3 1.5 0. 0.8\n"
      << "libeam2dNL 1 nodes 2 1 2 nlgeo 1\n"
      << "SimpleCS 1 area 0.01 Iy 8.e-6 beamShearCoeff 0.833333 material 1 set 1\n"
      << "IsoLE 1 d 0. E 210e9 n 0.3 tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 3 1 3 5 values 3 " << d [ 0 ] << " " << d [ 1 ] << " " << d [ 2 ] << " set 2\n"
      << "BoundaryCondition 2 loadTimeFunction 1 dofs 3 1 3 5 values 3 " << d [ 3 ] << " " << d [ 4 ] << " " << d [ 5 ] << " set 3\n"
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 1 1\nSet 3 nodes 1 2\n";
    Model m;
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const std::string base = "oofem_test_libeam2dnl_" + std::to_string(processTag) + "_" + std::to_string(++count);
    m.in = std::filesystem::temp_directory_path() / ( base + ".in" );
    m.out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream file(m.in);
        file << m.out.string() << "\n" << s.str();
    }
    OOFEMTXTDataReader dr(m.in.string() );
    m.problem = InstanciateProblem(dr, _processor, 0);
    m.problem->checkProblemConsistency();
    m.problem->init();
    TimeStep *tStep = m.problem->giveNextStep();
    Element *e = m.problem->giveDomain(1)->giveElement(1);
    e->giveCharacteristicVector(f, InternalForcesVector, VM_Total, tStep);
    e->giveCharacteristicMatrix(K, TangentStiffnessMatrix, tStep);
}
}

TEST_CASE("LIBeam2dNL nlgeo 1: a rigid motion with a large rotation has no internal forces", "[libeam2dnl]")
{
    // the rotation psi about y (z towards x) of the element about node 1 at (0.3, 0.1), and a translation
    const double x1 = 0.3, z1 = 0.1, x2 = 1.5, z2 = 0.8;
    for ( double psi : { 0.4, 2.5, -3., 7. } ) {
        INFO("rotation " << psi);
        const double c = std::cos(psi), s = std::sin(psi);
        // the new position of node 2: (dx, dz) rotated by psi about y: x' = c dx + s dz, z' = -s dx + c dz
        const double dx = x2 - x1, dz = z2 - z1;
        Dofs d = { 0.2, -0.1, psi, 0.2 + c * dx + s * dz - dx, -0.1 - s * dx + c * dz - dz, psi };
        FloatArray f;
        FloatMatrix K;
        forcesAndTangent(d, f, K);
        double kmax = 0.;
        for ( int i = 1; i <= 6; i++ ) {
            kmax = std::max( kmax, std::fabs( K.at(i, i) ) );
        }
        CHECK(kmax > 0.);
        CHECK(f.computeNorm() < 1.e-11 * kmax);
    }
}

TEST_CASE("LIBeam2dNL nlgeo 1: the tangent is the derivative of the internal forces", "[libeam2dnl]")
{
    // a deformed state with a large rotation (about 2 rad), bending, stretching and shear
    const Dofs d = { 0.05, -0.02, 1.9, -1.6, 0.9, 2.3 };
    FloatArray f0;
    FloatMatrix K;
    forcesAndTangent(d, f0, K);
    double kmax = 0.;
    for ( int i = 1; i <= 6; i++ ) {
        for ( int j = 1; j <= 6; j++ ) {
            kmax = std::max( kmax, std::fabs( K.at(i, j) ) );
        }
    }
    REQUIRE(f0.computeNorm() > 1.e-3 * kmax); // a deformed state: the forces are not zero
    const double h = 1.e-6;
    for ( int j = 0; j < 6; j++ ) {
        // central differences; the prescribed values are global DOFs, as are those of a 2D beam along x - the
        // element axes of the DOFs are rotated by the pitch, so the derivative is taken in global DOFs and rotated
        Dofs dp = d, dm = d;
        dp [ j ] += h;
        dm [ j ] -= h;
        FloatArray fp, fm;
        FloatMatrix Kp, Km;
        forcesAndTangent(dp, fp, Kp);
        forcesAndTangent(dm, fm, Km);
        FloatArray col;
        col.beDifferenceOf(fp, fm);
        col.times(0.5 / h);
        INFO("global DOF " << j + 1);
        // K is in the element axes of the DOFs: K R^T e_j is the derivative with respect to the global DOF j
        // (f and K both in element axes), so compare K R^T e_j with the difference of f
        FloatArray Kcol(6);
        const double pitch = std::atan2(0.8 - 0.1, 1.5 - 0.3), c = std::cos(pitch), s = std::sin(pitch);
        // R (element axes from global) for u, w of a node: [c s; -s c], rotations unchanged; R^T e_j
        FloatArray RTe(6);
        int node = j / 3, k = j % 3;
        if ( k == 0 ) {
            RTe [ 3 * node ] = c;
            RTe [ 3 * node + 1 ] = -s;
        } else if ( k == 1 ) {
            RTe [ 3 * node ] = s;
            RTe [ 3 * node + 1 ] = c;
        } else {
            RTe [ 3 * node + 2 ] = 1.;
        }
        Kcol.beProductOf(K, RTe);
        for ( int i = 0; i < 6; i++ ) {
            CHECK(std::fabs(Kcol [ i ] - col [ i ]) < 1.e-8 * kmax);
        }
    }
}
