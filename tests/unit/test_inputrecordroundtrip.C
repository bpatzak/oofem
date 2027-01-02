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


// Unit tests of the round trip of input records: DynamicInputRecord written as text (giveRecordInTXTFormat) and read
// back by the text reader, and the records of elements with parameters of their own (truss2d cs, truss3dnl initstretch)

#include "dynamicinputrecord.h"
#include "oofemtxtinputrecord.h"
#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "material.h"
#include "sm/Materials/isolinearelasticmaterial.h"
#include "inputrecord.h"
#include "oofemtxtdatareader.h"
#include "floatarray.h"
#include "util.h"

#include <catch2/catch_test_macros.hpp>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <string>
#include <system_error>
#include <vector>

using namespace oofem;

TEST_CASE("DynamicInputRecord written as text reads back the same values", "[inputrecord]")
{
    // strings were written without quotes (a string with a space was split) and doubles with 6 significant digits
    DynamicInputRecord dyn("rec", 3);
    dyn.setField(std::string("a file name.txt"), "name");
    dyn.setField(0.12345678901234567, "x");
    dyn.setField(FloatArray::fromIniList({ 1. / 3., -2.0000000000000004 }), "arr");
    dyn.setField(std::vector< std::string > { "one two", "three" }, "list");
    auto txt = std::make_shared< OOFEMTXTInputRecord >(1, dyn.giveRecordInTXTFormat() );
    std::string name;
    txt->giveField(name, "name");
    CHECK(name == "a file name.txt");
    double x;
    txt->giveField(x, "x");
    CHECK(x == 0.12345678901234567);
    FloatArray arr;
    txt->giveField(arr, "arr");
    REQUIRE(arr.giveSize() == 2);
    CHECK(arr [ 0 ] == 1. / 3.);
    CHECK(arr [ 1 ] == -2.0000000000000004);
    std::vector< std::string > list;
    txt->giveField(list, "list");
    REQUIRE(list.size() == 2);
    CHECK(list [ 0 ] == "one two");
    CHECK(list [ 1 ] == "three");
}

namespace {
/// The text record (giveInputRecord) of element 1 of a model of two nodes and one element (its record given).
std::string elementRecord(const std::string &domainType, const std::string &element)
{
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const std::string base = "oofem_test_irroundtrip_" + std::to_string(processTag) + "_" + std::to_string(++count);
    const auto in = std::filesystem::temp_directory_path() / ( base + ".in" );
    const auto out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream f(in);
        f << out.string() << "\nround trip\nLinearStatic nsteps 1 nmodules 0\ndomain " << domainType << "\nOutputManager\n"
          << "ndofman 2 nelem 1 ncrosssect 1 nmat 1 nbc 0 nic 0 nltf 1 nset 1\n"
          << "node 1 coords 3 0. 0. 0.\nnode 2 coords 3 1. 0. 1.\n" << element << "\n"
          << "SimpleCS 1 area 1. material 1 set 1\nIsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
          << "ConstantFunction 1 f(t) 1.0\nSet 1 allElements\n";
    }
    std::string rec;
    {
        OOFEMTXTDataReader dr(in.string() );
        auto problem = InstanciateProblem(dr, _processor, 0);
        problem->checkProblemConsistency();
        problem->init();
        DynamicInputRecord dyn;
        problem->giveDomain(1)->giveElement(1)->giveInputRecord(dyn);
        rec = dyn.giveRecordInTXTFormat();
    }
    std::error_code ec;
    std::filesystem::remove(in, ec);
    std::filesystem::remove(out, ec);
    return rec;
}
}

TEST_CASE("The records of truss2d and truss3dnl keep their own parameters", "[inputrecord]")
{
    // cs of truss2d and initstretch of truss3dnl were not written
    auto rec = std::make_shared< OOFEMTXTInputRecord >(1, elementRecord("2dTruss", "truss2d 1 nodes 2 1 2 cs 1") );
    int cs = 0;
    rec->giveField(cs, "cs");
    CHECK(cs == 1);
    rec = std::make_shared< OOFEMTXTInputRecord >(1, elementRecord("3d", "truss3dnl 1 nodes 2 1 2 initstretch 1.2345678901234567") );
    double stretch = 0.;
    rec->giveField(stretch, "initstretch");
    CHECK(stretch == 1.2345678901234567);
}

TEST_CASE("The record of a structural material keeps the parameters of its stress control", "[inputrecord]")
{
    // maxiter was not written
    const std::string element = "truss3d 1 nodes 2 1 2";
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_irroundtrip_mat_" + std::to_string(processTag);
    const auto in = std::filesystem::temp_directory_path() / ( base + ".in" );
    const auto out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream f(in);
        f << out.string() << "\nround trip\nLinearStatic nsteps 1 nmodules 0\ndomain 3d\nOutputManager\n"
          << "ndofman 2 nelem 1 ncrosssect 1 nmat 1 nbc 0 nic 0 nltf 1 nset 1\n"
          << "node 1 coords 3 0. 0. 0.\nnode 2 coords 3 1. 0. 1.\n" << element << "\n"
          << "SimpleCS 1 area 1. material 1 set 1\n"
          << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0. scstiffmode 2 screltol 1.e-5 scabstol 1.e-9 maxiter 7\n"
          << "ConstantFunction 1 f(t) 1.0\nSet 1 allElements\n";
    }
    std::string rec;
    {
        OOFEMTXTDataReader dr(in.string() );
        auto problem = InstanciateProblem(dr, _processor, 0);
        problem->checkProblemConsistency();
        problem->init();
        DynamicInputRecord dyn;
        problem->giveDomain(1)->giveMaterial(1)->giveInputRecord(dyn);
        rec = dyn.giveRecordInTXTFormat();
    }
    std::error_code ec;
    std::filesystem::remove(in, ec);
    std::filesystem::remove(out, ec);
    INFO(rec);
    auto txt = std::make_shared< OOFEMTXTInputRecord >(1, rec);
    int stiffmode = -1, maxiter = -1;
    double reltol = 0., abstol = 0.;
    txt->giveField(stiffmode, "scstiffmode");
    txt->giveField(reltol, "screltol");
    txt->giveField(abstol, "scabstol");
    txt->giveField(maxiter, "maxiter");
    CHECK(stiffmode == 2);
    CHECK(reltol == 1.e-5);
    CHECK(abstol == 1.e-9);
    CHECK(maxiter == 7);
}

TEST_CASE("A structural material refuses maxiter below 1", "[inputrecord]")
{
    // with maxiter 0 the iterations of the stress control never ran (and their error divided 0 by 0)
    IsotropicLinearElasticMaterial mat(1, nullptr);
    auto ir = std::make_shared< OOFEMTXTInputRecord >(1, "isole 1 d 1. e 1000. n 0.3 talpha 0. maxiter 0");
    CHECK_THROWS_AS(mat.initializeFrom(ir), ValueInputException);
    IsotropicLinearElasticMaterial valid(1, nullptr); // initializeFrom is meant to be called once per material
    auto ok = std::make_shared< OOFEMTXTInputRecord >(1, "isole 1 d 1. e 1000. n 0.3 talpha 0. maxiter 1");
    CHECK_NOTHROW(valid.initializeFrom(ok) );
}
