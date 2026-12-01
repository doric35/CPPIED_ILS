#pragma once

#include <optional>
#include "../include/structures.hpp"
#include "../include/utils.hpp"

// Helpers giving a cppied_context (and therefore its shared random number
// generator) to tests that exercise a component outside any fixture.
// Components hold the context by reference: it must outlive them.

inline constexpr const char* TEST_CONTEXT_CONFIG_PATH =
        PROJECT_SOURCE_DIR "/tests/configurations/test_config.txt";

// Fresh context read from the test configuration. When `seed` is given it is
// written as SEED in the configuration so the generator is reproducible;
// otherwise the context draws its own seed from std::random_device.
inline cppied_context make_test_context(std::optional<unsigned> seed = std::nullopt) {
    auto config = read_configuration(TEST_CONTEXT_CONFIG_PATH);
    if (seed)
        config["SEED"] = std::to_string(*seed);
    return cppied_context(std::move(config));
}

// Process-wide context for free-standing TESTs that only need a generator.
// Its state advances across tests, as the previous per-object generators did.
inline cppied_context& shared_test_context() {
    static cppied_context ctx = make_test_context();
    return ctx;
}
