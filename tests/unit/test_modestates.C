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
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library; if not, write to the Free Software
 *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */
// Unit tests of the element states of the modes of EigenValueDynamic and LinearStability: the stresses (and the other
// element values read from the material statuses) that the exports (doStepOutput) and setActiveVector give for a mode
// are those of the mode shape (the statuses held nothing, or the linear solution, for the modes)

#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "timestep.h"
#include "exportmodule.h"
#include "exportmodulemanager.h"
#include "oofemtxtdatareader.h"
#include "floatarray.h"
#include "logger.h"
#include "util.h"

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

using namespace oofem;

namespace {
/// An initialized model of one lspace brick (unit cube, bottom face fixed) with the given analysis record and loads.
struct Model {
    std::unique_ptr< EngngModel >problem;
    std::filesystem::path in, out;
    Model(const std::string &analysis, const std::string &loads, int nbc)
    {
        static const auto processTag = std::random_device {}();
        static int count = 0;
        const std::string base = "oofem_test_modestates_" + std::to_string(processTag) + "_" + std::to_string(++count);
        in = std::filesystem::temp_directory_path() / ( base + ".in" );
        out = std::filesystem::temp_directory_path() / ( base + ".out" );
        {
            std::ofstream f(in);
            f << out.string() << "\nmode states\n" << analysis << "\ndomain 3d\nOutputManager\n"
              << "ndofman 8 nelem 1 ncrosssect 1 nmat 1 nbc " << nbc << " nic 0 nltf 1 nset 3\n"
              << "node 1 coords 3 0. 0. 0.\nnode 2 coords 3 1. 0. 0.\nnode 3 coords 3 1. 1. 0.\nnode 4 coords 3 0. 1. 0.\n"
              << "node 5 coords 3 0. 0. 1.\nnode 6 coords 3 1. 0. 1.\nnode 7 coords 3 1. 1. 1.\nnode 8 coords 3 0. 1. 1.\n"
              << "lspace 1 nodes 8 5 6 7 8 1 2 3 4\nSimpleCS 1 material 1 set 1\n"
              << "IsoLE 1 d 1. E 1000. n 0.25 tAlpha 0.001\n"
              << "BoundaryCondition 1 loadTimeFunction 1 dofs 3 1 2 3 values 3 0. 0. 0. set 2\n" << loads
              << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 4 1 2 3 4\nSet 3 nodes 4 5 6 7 8\n";
        }
        OOFEMTXTDataReader dr(in.string() );
        problem = InstanciateProblem(dr, _processor, 0);
        problem->checkProblemConsistency();
        problem->init();
    }
    ~Model()
    {
        problem.reset();
        std::error_code ec;
        std::filesystem::remove(in, ec);
        std::filesystem::remove(out, ec);
    }
};

/// The strains of the points of element 1 (from the statuses), all after one another.
FloatArray strains(EngngModel *problem, TimeStep *tStep)
{
    Element *e = problem->giveDomain(1)->giveElement(1);
    FloatArray answer, v;
    for ( GaussPoint *gp : *e->giveDefaultIntegrationRulePtr() ) {
        e->giveIPValue(v, gp, IST_StrainTensor, tStep);
        answer.copySubVector(v, answer.giveSize() + 1);
    }
    return answer;
}

/// The largest difference of the stresses of the statuses from D eps of their strains (isotropic, E 1000, nu 0.25).
double stressError(EngngModel *problem, TimeStep *tStep)
{
    Element *e = problem->giveDomain(1)->giveElement(1);
    const double E = 1000., nu = 0.25, lambda = E * nu / ( ( 1. + nu ) * ( 1. - 2. * nu ) ), G = E / ( 2. * ( 1. + nu ) );
    double err = 0.;
    for ( GaussPoint *gp : *e->giveDefaultIntegrationRulePtr() ) {
        FloatArray eps, sig;
        e->giveIPValue(eps, gp, IST_StrainTensor, tStep);
        e->giveIPValue(sig, gp, IST_StressTensor, tStep);
        REQUIRE(eps.giveSize() == 6);
        REQUIRE(sig.giveSize() == 6);
        const double tr = eps.at(1) + eps.at(2) + eps.at(3);
        for ( int i = 1; i <= 3; i++ ) {
            err = std::max(err, std::fabs(sig.at(i) - ( lambda * tr + 2. * G * eps.at(i) ) ) );
            err = std::max(err, std::fabs(sig.at(i + 3) - G * eps.at(i + 3) ) );
        }
    }
    return err;
}

/// An export module that records, for each exported step, its number, the strains and the error of the stresses.
class ModeRecorder : public ExportModule
{
public:
    std::vector< int >numbers;
    std::vector< FloatArray >strainsOf;
    std::vector< double >errors;
    ModeRecorder(EngngModel *e) : ExportModule(1, e) { }
    void doOutput(TimeStep *tStep, bool forcedOutput = false) override
    {
        numbers.push_back(tStep->giveNumber() );
        strainsOf.push_back(strains(emodel, tStep) );
        errors.push_back(stressError(emodel, tStep) );
    }
    const char *giveClassName() const override { return "ModeRecorder"; }
};

/// Registers a ModeRecorder with the model and returns it (owned by the export module manager).
ModeRecorder *record(Model &m)
{
    std::unique_ptr< ExportModule >module = std::make_unique< ModeRecorder >(m.problem.get() );
    auto recorder = static_cast< ModeRecorder * >( module.get() );
    m.problem->giveExportModuleManager()->registerModule(module);
    return recorder;
}

/// Checks that the recorded steps are numbers and that each has strains and stresses D eps, the strains differing.
void checkRecorded(const ModeRecorder &r, const std::vector< int > &numbers)
{
    REQUIRE(r.numbers == numbers);
    for ( size_t k = 0; k < numbers.size(); k++ ) {
        INFO("step " << numbers [ k ]);
        CHECK(r.strainsOf [ k ].computeNorm() > 0.);
        CHECK(r.errors [ k ] <= 1.e-10 * 1000. * r.strainsOf [ k ].computeNorm() );
        if ( k > 0 ) {
            FloatArray d = r.strainsOf [ k ];
            d.subtract(r.strainsOf [ k - 1 ]);
            CHECK(d.computeNorm() > 1.e-6 * r.strainsOf [ k ].computeNorm() );
        }
    }
}
}

TEST_CASE("EigenValueDynamic: the element states of the exported modes", "[modestates]")
{
    Model m("EigenValueDynamic nroot 3 rtolv 1.e-10 nmodules 0", "", 1);
    auto recorder = record(m);
    m.problem->solveYourself();
    checkRecorded(*recorder, { 1, 2, 3 });
}

TEST_CASE("EigenValueDynamic: setActiveVector gives the element states of the mode", "[modestates]")
{
    Model m("EigenValueDynamic nroot 3 rtolv 1.e-10 nmodules 0", "", 1);
    m.problem->solveYourself();
    std::vector< FloatArray >modes;
    for ( int i = 1; i <= 3; i++ ) {
        INFO("mode " << i);
        m.problem->setActiveVector(i);
        TimeStep *tStep = m.problem->giveCurrentStep();
        auto eps = strains(m.problem.get(), tStep);
        CHECK(eps.computeNorm() > 0.);
        CHECK(stressError(m.problem.get(), tStep) <= 1.e-10 * 1000. * eps.computeNorm() );
        modes.push_back(eps);
    }
    FloatArray d = modes [ 0 ];
    d.subtract(modes [ 1 ]);
    CHECK(d.computeNorm() > 1.e-6 * modes [ 0 ].computeNorm() );
}

TEST_CASE("LinearStability: the element states of the exported linear solution and modes", "[modestates]")
{
    // the top face compressed; step 0 is the linear solution, 1 and 2 the buckling modes; afterwards the statuses
    // hold the linear solution again
    Model m("LinearStability nroot 2 rtolv 1.e-10 nmodules 0",
            "NodalLoad 2 loadTimeFunction 1 dofs 3 1 2 3 Components 3 0. 0. -1. set 3\n", 2);
    auto recorder = record(m);
    m.problem->solveYourself();
    checkRecorded(*recorder, { 0, 1, 2 });
    FloatArray d = strains(m.problem.get(), m.problem->giveCurrentStep() );
    d.subtract(recorder->strainsOf [ 0 ]);
    CHECK(d.computeNorm() <= 1.e-12 * recorder->strainsOf [ 0 ].computeNorm() );
}

TEST_CASE("LinearStability: setActiveVector gives the element states of the linear solution and of the modes", "[modestates]")
{
    Model m("LinearStability nroot 2 rtolv 1.e-10 nmodules 0",
            "NodalLoad 2 loadTimeFunction 1 dofs 3 1 2 3 Components 3 0. 0. -1. set 3\n", 2);
    m.problem->solveYourself();
    std::vector< FloatArray >states;
    for ( int i : { 1, 2, 0 } ) {
        INFO("step " << i);
        m.problem->setActiveVector(i);
        TimeStep *tStep = m.problem->giveCurrentStep();
        auto eps = strains(m.problem.get(), tStep);
        CHECK(eps.computeNorm() > 0.);
        CHECK(stressError(m.problem.get(), tStep) <= 1.e-10 * 1000. * eps.computeNorm() );
        states.push_back(eps);
    }
    FloatArray d = states [ 0 ];
    d.subtract(states [ 2 ]);
    CHECK(d.computeNorm() > 1.e-6 * states [ 0 ].computeNorm() );
}

TEST_CASE("EigenValueDynamic: a warning that the states of the modes include the temperature loads", "[modestates]")
{
    // the materials subtract the temperature strains from the strains of the mode shapes: warned once
    Model m("EigenValueDynamic nroot 3 rtolv 1.e-10 nmodules 0",
            "StructTemperatureLoad 2 loadTimeFunction 1 Components 2 10. 0. set 1\n", 2);
    record(m);
    int w0, e0, w1, e1;
    oofem_logger.getNumberOfWarningsAndErrors(w0, e0);
    m.problem->solveYourself();
    oofem_logger.getNumberOfWarningsAndErrors(w1, e1);
    CHECK(w1 - w0 == 1);
}
