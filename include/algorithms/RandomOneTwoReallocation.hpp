#pragma once

#include "MaximumOneTwoReallocation.hpp"
#include "../heuristics/ris_heuristic.hpp"

class RandomOneTwoReallocation : public MaximumOneTwoReallocation{
private:
    cppied_context& ctx;

protected:
    void setIncumbentMove() override;
    void applyNegativeGainsCorrection(std::vector<cost_t>& gains);

public:
    //----Constructors & Destructors----
    template<typename... Args>
    RandomOneTwoReallocation(cppied_context& c, Args&&... args) :
        MaximumOneTwoReallocation(std::forward<Args>(args)...),
        ctx(c){
            insertionCostBound = cost_t{MAX_INT, MAX_INT};
            insertionAlgorithm.setBound(insertionCostBound);
        }

    //----Getters----

    //----Setters----

    //----Member Functions----

    //----Static Functions----

    //----Friend Classes----
};
