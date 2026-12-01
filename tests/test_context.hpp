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

// Deletes every file of this run in WORKING_DIRECTORY: the LKH files
// (<run_id>.par/.tsp/.tour/.sol) and the Gurobi logs (<run_id>_*.log).
// Other runs' files are untouched. Never throws.
inline void remove_run_files(const cppied_context& ctx) noexcept {
    namespace fs = std::filesystem;
    auto dir_item = ctx.config.find("WORKING_DIRECTORY");
    if (dir_item == ctx.config.end() || ctx.run_id.empty())
        return;
    std::error_code ec;
    for (const auto& entry : fs::directory_iterator(dir_item->second, ec)) {
        const std::string name = entry.path().filename().string();
        if (name.rfind(ctx.run_id + ".", 0) == 0 || name.rfind(ctx.run_id + "_", 0) == 0) {
            std::error_code remove_ec;
            fs::remove(entry.path(), remove_ec);
        }
    }
}

// Calls remove_run_files when the scope ends, also on an early ASSERT return.
struct run_files_guard {
    const cppied_context& ctx;
    ~run_files_guard() { remove_run_files(ctx); }
};

// Process-wide context for free-standing TESTs that only need a generator.
// Its state advances across tests, as the previous per-object generators did.
inline cppied_context& shared_test_context() {
    static cppied_context ctx = make_test_context();
    return ctx;
}
