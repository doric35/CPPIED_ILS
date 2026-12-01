#pragma once

#include "../structures.hpp"

namespace tsp{
    struct edge{
        int source;
        int target;
        int cost;
    };

    struct node{
        int id;
        int cluster_id;
        segment s;
    };

    struct cluster{
        int id;
        std::vector<int> nodes;
    };

    struct GTSPGraph{
        std::vector<node>    nodes;
        std::vector<cluster> clusters;

        Eigen::MatrixXi cost;

        std::vector<int> tour;

        int penalty;
    };
}

class tsp_engine{
public:
    tsp_engine(const cppied_context& c) : ctx(c){

    }
    std::vector<int> lkh(Eigen::Ref<Eigen::MatrixXi> C,
                         std::vector<int>& warm_start);
    void gtsp_to_atsp(tsp::GTSPGraph& graph);
    void gtsp_to_sgtsp(tsp::GTSPGraph& graph);
    void sgtsp_to_atsp(tsp::GTSPGraph& graph);

    void tsp_tour_to_gtsp_tour(std::vector<int>& tour,
                               std::vector<std::shared_ptr<tsp::cluster>>& map);
    void write_configuration(std::vector<int>& warm_start);
    void write_instance_file(Eigen::Ref<Eigen::MatrixXi> C);
    void write_data(Eigen::Ref<Eigen::MatrixXi> C,
                         std::ofstream& problem_stream);
    void write_lkh_params(std::ofstream& out);
    void write_initial_tour(std::vector<int>& warm_start);
    void read_solution(std::vector<int>& container);
    // Every file the engine writes or LKH outputs, per run.
    static constexpr std::array<const char*, 4> FILE_EXTENSIONS = {".par", ".tsp", ".tour", ".sol"};

    // WORKING_DIRECTORY/<ctx.run_id><extension>, e.g. file(ctx, ".tsp").
    [[nodiscard]] static std::filesystem::path file(const cppied_context& c, const std::string& extension) {
        return std::filesystem::path(c.config.at("WORKING_DIRECTORY")) / (c.run_id + extension);
    }
    [[nodiscard]] std::filesystem::path file(const std::string& extension) const {
        return file(ctx, extension);
    }

    // Removes this run's LKH files (call once the run is over). Never throws:
    // missing files or a missing WORKING_DIRECTORY are ignored.
    static void remove_files(const cppied_context& c) noexcept {
        if (!c.config.contains("WORKING_DIRECTORY"))
            return;
        for (const char* extension : FILE_EXTENSIONS) {
            std::error_code ec;
            std::filesystem::remove(file(c, extension), ec);
        }
    }
private:
    const cppied_context& ctx;
    std::unordered_set<std::string> noGoods = {"PROBLEM_FILE", "INITIAL_TOUR_FILE", "OUTPUT_TOUR_FILE"};
};