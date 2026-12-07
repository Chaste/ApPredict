/*

Copyright (c) 2005-2026, University of Oxford.
All rights reserved.

University of Oxford means the Chancellor, Masters and Scholars of the
University of Oxford, having an administrative office at Wellington
Square, Oxford OX1 2JD, UK.

This file is part of Chaste.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:
 * Redistributions of source code must retain the above copyright notice,
   this list of conditions and the following disclaimer.
 * Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.
 * Neither the name of the University of Oxford nor the names of its
   contributors may be used to endorse or promote products derived from this
   software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

*/

#ifndef _TESTPACESOLVER_HPP_
#define _TESTPACESOLVER_HPP_

#include <cxxtest/TestSuite.h>

#include <algorithm>
#include <vector>

// Chaste includes
#include "RegularStimulus.hpp"
#include "SimpleStimulus.hpp"

// ApPredict includes
#include "PaceSolver.hpp"
#include "SetupModel.hpp"

// Final Chaste include for making parallel work...
#include "FakePetscSetup.hpp"

class TestPaceSolver : public CxxTest::TestSuite
{
public:
    void TestExceptions()
    {
        SetupModel setup(1.0, 2u); // ten Tusscher 2006 at 1Hz
        boost::shared_ptr<AbstractCvodeCell> p_model = setup.GetModel();

        boost::shared_ptr<RegularStimulus> p_good_stimulus = boost::static_pointer_cast<RegularStimulus>(p_model->GetStimulusFunction());

        p_model->SetStimulusFunction(boost::shared_ptr<SimpleStimulus>(new SimpleStimulus(-50, 1.0, 1.0)));
        TS_ASSERT_THROWS_THIS(PaceSolver::SolvePacesRecordingInternalSteps(p_model, 1u),
                              "PaceSolver only works with cells that have a RegularStimulus set.");

        // Stimulus running past the end of the pace
        p_model->SetStimulusFunction(boost::shared_ptr<RegularStimulus>(new RegularStimulus(-50, 2.0, 1000.0, 999.0)));
        TS_ASSERT_THROWS_THIS(PaceSolver::SolvePacesRecordingInternalSteps(p_model, 1u),
                              "PaceSolver needs the stimulus to start and finish within each pace, but it starts at "
                              "999ms and finishes at 1001ms, with a period of 1000ms.");

        // Stimulus starting before the pace
        p_model->SetStimulusFunction(boost::shared_ptr<RegularStimulus>(new RegularStimulus(-50, 2.0, 1000.0, -1.0)));
        TS_ASSERT_THROWS_CONTAINS(PaceSolver::SolvePacesRecordingInternalSteps(p_model, 1u),
                                  "but it starts at -1ms");
    }

    void TestSolvingPacesAndVoltageDerivatives()
    {
        SetupModel setup(1.0, 2u); // ten Tusscher 2006 at 1Hz
        boost::shared_ptr<AbstractCvodeCell> p_model = setup.GetModel();
        boost::shared_ptr<RegularStimulus> p_stimulus = boost::static_pointer_cast<RegularStimulus>(p_model->GetStimulusFunction());
        const double period = p_stimulus->GetPeriod();
        const double stim_start = p_stimulus->GetStartTime();
        const double stim_end = stim_start + p_stimulus->GetDuration();
        const unsigned num_paces = 2u;
        const unsigned voltage_index = p_model->GetSystemInformation()->GetStateVariableIndex("membrane_voltage");

        const std::vector<double> initial_state = MakeStdVec(p_model->rGetStateVariables());

        // Reference solution sampled regularly at 0.1ms, as ApPredict used to do.
        const double max_dt = std::min(0.1, p_stimulus->GetDuration());
        OdeSolution sampled_solution = p_model->Solve(0, num_paces * period, max_dt, 0.1);
        const std::vector<double> sampled_final_state = MakeStdVec(p_model->rGetStateVariables());

        // Settings we expect to be restored afterwards
        p_model->SetStateVariables(initial_state);
        p_model->SetMaxSteps(12345);
        p_model->SetMinimalReset(true);

        OdeSolution solution = PaceSolver::SolvePacesRecordingInternalSteps(p_model, num_paces);

        TS_ASSERT_EQUALS(p_model->GetMaxSteps(), 12345);
        TS_ASSERT_EQUALS(p_model->GetMinimalReset(), true);
        TS_ASSERT_EQUALS(p_model->GetForceReset(), false);

        const std::vector<double>& r_times = solution.rGetTimes();
        const std::vector<std::vector<double> >& r_states = solution.rGetSolutions();
        TS_ASSERT_EQUALS(solution.GetNumberOfTimeSteps() + 1u, r_times.size());
        TS_ASSERT_EQUALS(r_states.size(), r_times.size());
        TS_ASSERT_EQUALS(r_times.front(), 0.0);
        TS_ASSERT_EQUALS(r_times.back(), num_paces * period);
        TS_ASSERT(r_states.front() == initial_state);
        TS_ASSERT(r_states.back() == MakeStdVec(p_model->rGetStateVariables()));

        // Times increase, and include the start and end of each stimulus and pace exactly.
        for (unsigned i = 1; i < r_times.size(); i++)
        {
            TS_ASSERT_LESS_THAN(r_times[i - 1], r_times[i]);
        }
        for (unsigned pace = 0; pace < num_paces; pace++)
        {
            for (double t : { pace * period + stim_start, pace * period + stim_end, (pace + 1) * period })
            {
                TS_ASSERT(std::binary_search(r_times.begin(), r_times.end(), t));
            }
        }

        // Far fewer points than regular 0.1ms sampling, but the same answer.
        TS_ASSERT_LESS_THAN(3 * r_times.size(), sampled_solution.rGetTimes().size());
        for (unsigned i = 0; i < sampled_final_state.size(); i++)
        {
            TS_ASSERT_DELTA(r_states.back()[i], sampled_final_state[i], 1e-4 * std::max(1.0, fabs(sampled_final_state[i])));
        }
        std::vector<double> voltages = solution.GetVariableAtIndex(voltage_index);
        std::vector<double> sampled_voltages = sampled_solution.GetVariableAtIndex(voltage_index);
        TS_ASSERT_DELTA(*std::max_element(voltages.begin(), voltages.end()),
                        *std::max_element(sampled_voltages.begin(), sampled_voltages.end()), 0.05);

        // Exact voltage derivatives
        std::vector<double> dvdt = PaceSolver::CalculateVoltageDerivatives(p_model, solution);
        TS_ASSERT_EQUALS(dvdt.size(), r_times.size());

        // Around the steepest point of the upstroke the steps are small, so a central difference should be close.
        const unsigned i_max = std::max_element(dvdt.begin(), dvdt.end()) - dvdt.begin();
        TS_ASSERT_LESS_THAN(0u, i_max);
        TS_ASSERT_LESS_THAN(i_max, r_times.size() - 1u);
        const double central_difference = (voltages[i_max + 1] - voltages[i_max - 1]) / (r_times[i_max + 1] - r_times[i_max - 1]);
        TS_ASSERT_DELTA(central_difference, dvdt[i_max], 0.05 * dvdt[i_max]);
        TS_ASSERT_LESS_THAN(200.0, dvdt[i_max]); // TT06 upstroke is around 375 mV/ms
        TS_ASSERT_LESS_THAN(dvdt[i_max], 500.0);

        // And a regularly sampled finite difference underestimates it.
        double max_sampled_fd = -DBL_MAX;
        for (unsigned i = 1; i < sampled_voltages.size(); i++)
        {
            max_sampled_fd = std::max(max_sampled_fd, (sampled_voltages[i] - sampled_voltages[i - 1]) / 0.1);
        }
        TS_ASSERT_LESS_THAN(max_sampled_fd, 0.95 * dvdt[i_max]);
    }
};

#endif // _TESTPACESOLVER_HPP_
