
#include "DfsUtil.h"
#include <tbb/global_control.h>
#include <tbb/parallel_for_each.h>
#include <atomic>

/**
 * Build Iterators for top k search.
 * @return the final DfsFRIterator
 */
DfsFRIterator *DfsUtilCompressedVector::BuildIteratorTree(const shared_ptr<TopKSearchPlan> tree_search_plan,
                                                          DfsHelpInfo *dfs_help_info) {

  auto root_plan = tree_search_plan->tree_root_;
  auto root_var = root_plan->var_id;

  // from top to down, build the structure
  auto root_candidate_ids = (*dfs_help_info->id_caches)[root_var];

  set<TYPE_ENTITY_LITERAL_ID> root_candidate;

#ifdef FQ_COEFFICIENT
  auto coefficient_it = dfs_help_info->coefficients->find(dfs_help_info->bgp_query->get_var_name_by_id((root_var)));
  bool has_coefficient = coefficient_it != dfs_help_info->coefficients->end();
  double coefficient = has_coefficient? (*coefficient_it).second:0.0;
#endif // FQ_COEFFICIENT
  // calculating scores
  shared_ptr<std::map<TYPE_ENTITY_LITERAL_ID, double>> node_score = nullptr;

  // build
  for (auto root_id : *root_candidate_ids->getList()) {
    root_candidate.insert(root_id);
  }
#ifdef TOPK_DEBUG_INFO
  cout<<"ROOT has"<< root_candidate.size()<<" ids"<<endl;
#endif

#ifdef FQ_COEFFICIENT
  if(has_coefficient)
    node_score = GetChildNodeScores(coefficient,root_candidate, false, nullptr, nullptr,
                                    nullptr,dfs_help_info->env);
#endif

#ifdef ITERATOR_COUNT
  search_node_count += root_candidate.size();
  cout << "PTAB, search_node_count = " << search_node_count << endl;
#endif

  // each node's descendents are OW first and FRs last
  std::vector<std::map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>>> descendents_FRs;

  std::vector<std::map<TYPE_ENTITY_LITERAL_ID, // parent id
                       std::pair<std::shared_ptr<DfsOWIterator>, // its OW
                                 NodeOneChildVarPredicatesPtr>>> // predicate correspond to the OW
  descendents_OWs;

  descendents_FRs.reserve(root_plan->descendents_fr_num_);
  descendents_OWs.reserve(root_plan->descendents_ow_num_);

  std::set<TYPE_ENTITY_LITERAL_ID> deleted_root_ids;
  unsigned descendents_num = root_plan->descendents_.size();

  for (unsigned descendent_i = 0; descendent_i < descendents_num; descendent_i++) {
    auto descendent_plan = root_plan->descendents_[descendent_i];
    auto descendent_tree_edges_plan = root_plan->tree_edges_[descendent_i];
    auto is_fr = !descendent_plan->descendents_.empty();

    if (is_fr) {
      // 判断是走dfs还是bfs
      if (dfs_help_info->max_leaf_distance_[root_var] <= 3) {
        std::map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>> descendent_iterators;
        // an useless var
        size_t fq_distinct_level = 0;
        size_t fq_uncertain_level = 0;
        std::set<TYPE_ENTITY_LITERAL_ID> deleted_child_this_iterator;
        auto fq_id_it = root_candidate.begin();
        while (fq_id_it != root_candidate.end()) {
          auto fq_id = *fq_id_it;
          auto fr = ExploreFRs(fq_id,
                               descendent_plan->var_id,
                               fq_distinct_level,
                               fq_uncertain_level,
                               *descendent_tree_edges_plan,
                               dfs_help_info);
          // invalid fq
          if (fr == nullptr || fr->Empty())
            fq_id_it = root_candidate.erase(fq_id_it);
          else {
            descendent_iterators[fq_id] = std::move(fr);
            fq_id_it++;
          }
        }
        descendents_FRs.push_back(std::move(descendent_iterators));
      } else {
        auto descendent_iterators = GenerateFRs(descendent_plan->var_id,
                                                descendent_tree_edges_plan,
                                                root_candidate,
                                                deleted_root_ids,
                                                descendent_plan,
                                                dfs_help_info);
        descendents_FRs.push_back(std::move(descendent_iterators));
      }
    } else {
      std::map<TYPE_ENTITY_LITERAL_ID, // parent id
               std::pair<std::shared_ptr<DfsOWIterator>, // its OW
                         NodeOneChildVarPredicatesPtr>> // predicate correspond to the OW
      descendent_iterators;

      auto fq_id_it = root_candidate.begin();
      while (fq_id_it != root_candidate.end()) {
        auto fq_id = *fq_id_it;
        // an useless var
        size_t ow_distinct_level = 0;
        size_t ow_uncertain_level = 0;
        auto ow_pair = ExploreOW(fq_id,
                                 descendent_plan->var_id,
                                 ow_distinct_level,
                                 ow_uncertain_level,
                                 *descendent_tree_edges_plan,
                                 dfs_help_info);
        // invalid fq
        if (ow_pair.first == nullptr || ow_pair.first->Empty())
          fq_id_it = root_candidate.erase(fq_id_it);
        else {
//#ifdef ITERATOR_COUNT
//    search_node_count += ow_pair.;
//#endif
          descendent_iterators[fq_id] = std::move(ow_pair);
          fq_id_it++;
        }
      }
      descendents_OWs.push_back(std::move(descendent_iterators));
    }
  }


  // assembling all FQ into one FR
  // constructing children' FQs
  auto child_fqs = AssemblingFrOw(root_candidate, root_var, dfs_help_info->k,
                                  node_score, descendents_FRs, descendents_OWs);

  auto empty_pre = make_shared<OnePointPredicateVec>();
  auto fr = new DfsFRIterator();
  // constructing parents' FRs
  for (const auto &root_id_fq : child_fqs) {
    auto root_id = root_id_fq.first;
    auto fq_pointer = root_id_fq.second;
    fr->Insert(root_id, fq_pointer, empty_pre);
  }
  // means fully explored
  fr->SetNotFullyExplored(false);
#ifdef TOPK_DEBUG_INFO
  cout<<"ROOT has"<< root_candidate.size()<<"ids "<<", FR has "<<child_fqs.size()<<" FQs"<<endl;
#endif
#ifdef ITERATOR_COUNT
  FR_NUM++;
#endif
  return fr;
}

DfsFRIterator *DfsUtilCompressedVector::BuildIteratorTreeParallel(const shared_ptr<TopKSearchPlan> tree_search_plan, DfsHelpInfo *dfs_help_info, int t_num) {

    auto root_plan = tree_search_plan->tree_root_;
    auto root_var = root_plan->var_id;

    // from top to down, build the structure
    auto root_candidate_ids = (*dfs_help_info->id_caches)[root_var];
    auto root_candidate_list = root_candidate_ids->getList();

    std::set<TYPE_ENTITY_LITERAL_ID> root_candidate(root_candidate_list->begin(), root_candidate_list->end());
    vector<bool> root_candidate_mask(root_candidate_list->size(), true);

#ifdef FQ_COEFFICIENT
    auto coefficient_it = dfs_help_info->coefficients->find(dfs_help_info->bgp_query->get_var_name_by_id((root_var)));
  bool has_coefficient = coefficient_it != dfs_help_info->coefficients->end();
  double coefficient = has_coefficient? (*coefficient_it).second:0.0;
#endif // FQ_COEFFICIENT
    // calculating scores
    shared_ptr<std::map<TYPE_ENTITY_LITERAL_ID, double>> node_score = nullptr;

    // build
#ifdef TOPK_DEBUG_INFO
    cout<<"ROOT has"<< root_candidate.size()<<" ids"<<endl;
#endif

#ifdef FQ_COEFFICIENT
    if(has_coefficient)
    node_score = GetChildNodeScores(coefficient,root_candidate, false, nullptr, nullptr,
                                    nullptr,dfs_help_info->env);
#endif

#ifdef ITERATOR_COUNT
    search_node_count += root_candidate.size();
    cout << "PTAB, search_node_count = " << search_node_count << endl;
#endif

    // each node's descendents are OW first and FRs last
    std::vector<tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>>> descendents_FRs;

    std::vector<tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID, // parent id
            std::pair<std::shared_ptr<DfsOWIterator>, // its OW
                    NodeOneChildVarPredicatesPtr>>> // predicate correspond to the OW
    descendents_OWs;

    descendents_FRs.reserve(root_plan->descendents_fr_num_);
    descendents_OWs.reserve(root_plan->descendents_ow_num_);

    unsigned descendents_num = root_plan->descendents_.size();

    for (unsigned descendent_i = 0; descendent_i < descendents_num; descendent_i++) {
        auto descendent_plan = root_plan->descendents_[descendent_i];
        auto descendent_tree_edges_plan = root_plan->tree_edges_[descendent_i];
        auto is_fr = !descendent_plan->descendents_.empty();

        if (is_fr) {
            // 判断是走dfs还是bfs
            if (dfs_help_info->max_leaf_distance_[root_var] <= 3) {
                tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>> descendent_iterators;
                std::set<TYPE_ENTITY_LITERAL_ID> deleted_child_this_iterator;

                tbb::concurrent_set<int> deleted_root_candidates_index;

#pragma omp parallel num_threads(t_num)
                {
                    // an useless var
                    size_t fq_distinct_level = 0;
                    size_t fq_uncertain_level = 0;

#pragma omp for schedule(dynamic)
                    for (int index = 0; index < root_candidate_mask.size(); ++index) {
                        if (!root_candidate_mask[index]) continue;
                        auto fq_id = root_candidate_list->at(index);
                        auto fr = ExploreFRsParallel(fq_id,
                                             descendent_plan->var_id,
                                             fq_distinct_level,
                                             fq_uncertain_level,
                                             *descendent_tree_edges_plan,
                                             dfs_help_info, t_num);
                        // invalid fq
                        if (fr == nullptr || fr->Empty()) {
                            deleted_root_candidates_index.insert(index);
                        } else {
                            descendent_iterators[fq_id] = std::move(fr);
                        }
                    }
                }
                for (auto index : deleted_root_candidates_index) {
                    root_candidate_mask[index] = false;
                    root_candidate.erase(root_candidate_list->at(index));
                }
                descendents_FRs.push_back(std::move(descendent_iterators));
            } else {
                tbb::concurrent_set<TYPE_ENTITY_LITERAL_ID> deleted_root_ids;
                auto descendent_iterators = GenerateFRsParallel(descendent_plan->var_id,
                                                                descendent_tree_edges_plan,
                                                                root_candidate,
                                                                deleted_root_ids,
                                                                descendent_plan,
                                                                dfs_help_info, t_num);
                descendents_FRs.push_back(std::move(descendent_iterators));
            }
        } else {
            tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID,
                    std::pair<std::shared_ptr<DfsOWIterator>,
                    NodeOneChildVarPredicatesPtr>>
                                                descendent_iterators;

            tbb::concurrent_set<int> deleted_root_candidates_index;

#pragma omp parallel num_threads(t_num)
            {
#pragma omp for schedule(dynamic, 2)  // 调整chunk_size
                for (int index = 0; index < root_candidate_mask.size(); ++index) {
                    if (!root_candidate_mask[index]) continue;

                    auto fq_id = root_candidate_list->at(index);
                    auto ow_pair = ExploreOWParallel(fq_id,
                                                     descendent_plan->var_id,
                                                     *descendent_tree_edges_plan,
                                                     dfs_help_info, t_num);

                    if (ow_pair.first == nullptr || ow_pair.first->Empty()) {
                        deleted_root_candidates_index.insert(index);
                    } else {
                        descendent_iterators.emplace(fq_id, std::move(ow_pair));
                    }
                }
            }

            for (auto index : deleted_root_candidates_index) {
                root_candidate_mask[index] = false;
                root_candidate.erase(root_candidate_list->at(index));
            }

            descendents_OWs.push_back(std::move(descendent_iterators));
        }
    }


    // assembling all FQ into one FR
    // constructing children' FQs
    auto child_fqs = AssemblingFrOwParallel(root_candidate, root_var, dfs_help_info->k,
                                    node_score, descendents_FRs, descendents_OWs);

    auto empty_pre = make_shared<OnePointPredicateVec>();
    auto fr = new DfsFRIterator();
    // constructing parents' FRs
    for (const auto &root_id_fq : child_fqs) {
        auto root_id = root_id_fq.first;
        auto fq_pointer = root_id_fq.second;
        fr->Insert(root_id, fq_pointer, empty_pre);
    }
    // means fully explored
    fr->SetNotFullyExplored(false);
#ifdef TOPK_DEBUG_INFO
    cout<<"ROOT has"<< root_candidate.size()<<"ids "<<", FR has "<<child_fqs.size()<<" FQs"<<endl;
#endif
#ifdef ITERATOR_COUNT
    FR_NUM++;
#endif
    return fr;
}

/**
 * Assembling FQ Iterators by OW/FR mappings
 * OW first and FR last
 * @return map<FQ id,pointer to DfsFQIterator>
 */
std::map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFQIterator>>
DfsUtilCompressedVector::AssemblingFrOw(std::set<TYPE_ENTITY_LITERAL_ID> &fq_ids,
                                        int fq_var_id, int k,
                                        std::shared_ptr<std::map<TYPE_ENTITY_LITERAL_ID, double>> &node_scores,
                                        std::vector<std::map<TYPE_ENTITY_LITERAL_ID,
                                                             std::shared_ptr<DfsFRIterator> >> &descendents_FRs,
                                        std::vector<
                                            std::map<TYPE_ENTITY_LITERAL_ID, // parent id
                                                     std::pair<std::shared_ptr<DfsOWIterator>, // its OW
                                                               NodeOneChildVarPredicatesPtr>>> // predicate correspond to the OW
                                        &descendents_OWs) {
  auto ow_size = descendents_OWs.size();
  auto fr_size = descendents_FRs.size();
  auto child_type_num = ow_size + fr_size;
  std::map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFQIterator>> id_fqs;
  for (auto fq_id : fq_ids) {
    double score = 0.0;
    if (node_scores != nullptr)
      score = (*node_scores)[fq_id];
    auto fq = make_shared<DfsFQIterator>(k, fq_id, fq_var_id, child_type_num, score);
    // assembling fq
    bool flag = true;
    for (decltype(child_type_num) i = 0; i < ow_size; i++) {
      fq->Insert(descendents_OWs[i][fq_id].first);
      fq->AddOneTypePredicate(descendents_OWs[i][fq_id].second);
    }
    for (decltype(child_type_num) i = 0; i < fr_size; i++) {
      if (!descendents_FRs[i][fq_id]) {flag = false; break;}
      fq->Insert(descendents_FRs[i][fq_id]);
    }
    if (!flag) continue;
    id_fqs[fq_id] = fq;
    fq->Estimate();
#ifdef SHOW_SCORE
    cout<<"FQ["<<fq_id<<"], the min score are "<<fq->pool_[0].cost<<endl;
#endif
#ifdef ITERATOR_COUNT
    FQ_NUM++;
#endif
  }
  return id_fqs;
}

std::map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFQIterator>>
DfsUtilCompressedVector::AssemblingFrOwParallel(std::set<TYPE_ENTITY_LITERAL_ID> &fq_ids,
                                        int fq_var_id, int k,
                                        std::shared_ptr<std::map<TYPE_ENTITY_LITERAL_ID, double>> &node_scores,
                                        std::vector<tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID,
                                                std::shared_ptr<DfsFRIterator> >> &descendents_FRs,
                                        std::vector<
                                                tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID, // parent id
                                                        std::pair<std::shared_ptr<DfsOWIterator>, // its OW
                                                                NodeOneChildVarPredicatesPtr>>> // predicate correspond to the OW
                                        &descendents_OWs) {
    auto ow_size = descendents_OWs.size();
    auto fr_size = descendents_FRs.size();
    auto child_type_num = ow_size + fr_size;
    std::map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFQIterator>> id_fqs;
    for (auto fq_id : fq_ids) {
        double score = 0.0;
        if (node_scores != nullptr)
            score = (*node_scores)[fq_id];
        auto fq = make_shared<DfsFQIterator>(k, fq_id, fq_var_id, child_type_num, score);
        // assembling fq
        bool flag = true;
        for (decltype(child_type_num) i = 0; i < ow_size; i++) {
            fq->Insert(descendents_OWs[i][fq_id].first);
            fq->AddOneTypePredicate(descendents_OWs[i][fq_id].second);
        }
        for (decltype(child_type_num) i = 0; i < fr_size; i++) {
            if (!descendents_FRs[i][fq_id]) {flag = false; break;}
            fq->Insert(descendents_FRs[i][fq_id]);
        }
        if (!flag) continue;
        id_fqs[fq_id] = fq;
        fq->Estimate();
#ifdef SHOW_SCORE
        cout<<"FQ["<<fq_id<<"], the min score are "<<fq->pool_[0].cost<<endl;
#endif
#ifdef ITERATOR_COUNT
        FQ_NUM++;
#endif
    }
    return id_fqs;
}

std::shared_ptr<DfsFQIterator>
DfsUtilCompressedVector::AssemblingTheFq(TYPE_ENTITY_LITERAL_ID fq_id,
                                         double node_score, int fq_var_id, int k,
                                         std::vector<std::shared_ptr<DfsFRIterator>> &descendents_FRs,
                                         std::vector<std::pair<std::shared_ptr<DfsOWIterator>,
                                                               NodeOneChildVarPredicatesPtr>> &descendents_OWs) {
  auto ow_size = descendents_OWs.size();
  auto fr_size = descendents_FRs.size();
  auto child_type_num = ow_size + fr_size;
  //double score=0.0;
  auto fq = make_shared<DfsFQIterator>(k, fq_id, fq_var_id, child_type_num, node_score);
  // assembling fq
  for (decltype(child_type_num) i = 0; i < ow_size; i++) {
    fq->Insert(descendents_OWs[i].first);
    fq->AddOneTypePredicate(descendents_OWs[i].second);
  }
  for (decltype(child_type_num) i = 0; i < fr_size; i++)
    fq->Insert(descendents_FRs[i]);
  fq->Estimate();
#ifdef SHOW_SCORE
  cout<<"FQ["<<fq_id<<"], the min score are "<<fq->pool_[0].cost<<endl;
#endif
#ifdef ITERATOR_COUNT
  FQ_NUM++;
#endif

  return fq;
}

std::pair<std::shared_ptr<DfsOWIterator>, // its OW
          NodeOneChildVarPredicatesPtr> // predicate correspond to the OW
DfsUtilCompressedVector::ExploreOW(TYPE_ENTITY_LITERAL_ID parent_id,
                                   int child_var,
                                   size_t &distinct_level,
                                   size_t &uncertain_level,
                                   const TopKPlanUtil::TreeEdge &tree_edges,
                                   DfsHelpInfo *dfs_help_info) {
  auto coefficient_it = dfs_help_info->coefficients->find(dfs_help_info->bgp_query->get_var_name_by_id((child_var)));
  bool has_coefficient = coefficient_it != dfs_help_info->coefficients->end();
  double coefficient = has_coefficient ? (*coefficient_it).second : 0.0;
  auto hop_index = dfs_help_info->hop_index;
  // 这里加上 HopIndex 的判断
  // const auto &node_info = hop_index->GetNodeInfo(parent_id);
  auto pre_constant = tree_edges.predicate_constant_[0];
  auto pre_id = tree_edges.predicate_ids_[0];
  bool valid_pre_to_num = hop_index->IsValidPredicateToNumber(pre_id);
  if (has_coefficient && tree_edges.predicate_ids_.size() == 1 && pre_constant &&
      tree_edges.directions_[0] == TopKPlanUtil::EdgeDirection::OUT && valid_pre_to_num) {
    // Try save time by using hop info
    // auto pre_pos = node_info.GetPrePosition(pre_id);
    auto pre_pos = hop_index->GetOffset(parent_id, pre_id);
    if (pre_pos == static_cast<size_t>(-1))
      return make_pair(std::shared_ptr<DfsOWIterator>(nullptr), NodeOneChildVarPredicatesPtr(nullptr));

    auto value_startD = D_HOP_LOG * pre_pos;
    auto hop1min_value = hop_index->min_values_[value_startD];
    auto hop1max_value = hop_index->max_values_[value_startD];

    uncertain_level = distinct_level = 0;
    for (unsigned int range_i = 1; range_i < D_HOP_LOG; range_i++) {
      auto range_state = hop_index->mask_[value_startD + range_i];
      if (range_state == RangeState::NoExist)
        distinct_level = 1 << range_i; // the max distinct_level
      else if (range_state == RangeState::UnExact && uncertain_level == 0)
        uncertain_level = 1 << range_i; // the min uncertain_level
    }
    // use hop info to fast return an OW,
    // condition below ensures that the OW has only one node
    if (hop_index->mask_[value_startD] == RangeState::Exact) {
      auto ow = make_shared<DfsOWIterator>();
      ow->estimate_[0] = coefficient >= 0 ? hop1min_value : hop1max_value;
      ow->estimate_[0] *= coefficient;
      ow->SetExhausted(true);
      for (unsigned int range_i = 1; range_i < D_HOP_LOG; range_i++) {
        auto range_state = hop_index->mask_[value_startD + range_i];
        if (range_state == RangeState::Exact) {
          ow->estimate_[range_i] = coefficient >= 0 ?
                                   hop_index->min_values_[value_startD + range_i] :
                                   hop_index->max_values_[value_startD + range_i];
          ow->estimate_[range_i] *= coefficient;
        } else
          ow->estimate_[range_i] = ow->estimate_[range_i - 1];
      }
      auto correspond_node = hop_index->corresponding_nodes[pre_pos];
      element e{};
      e.index = 0;
      e.cost = ow->estimate_[0];
      e.node = correspond_node;
      ow->pool_.push_back(e);

      auto ow_predicates = make_shared<NodeOneChildVarPredicates>();
      auto pre_ids = make_shared<OnePointPredicateVec>();
      if (!tree_edges.predicate_constant_[0])
        pre_ids->push_back(tree_edges.predicate_ids_[0]);
      (*ow_predicates)[correspond_node] = pre_ids;
#ifdef ITERATOR_COUNT
      OW_NUM++;
#endif
      return make_pair(ow, std::move(ow_predicates));
    }
    // else go as common
  }

  auto child_candidates = TopKUtil::DfsExtendTreeEdge(parent_id, child_var, tree_edges, dfs_help_info->env);

  if (child_candidates == nullptr || child_candidates->Empty())
    return make_pair(std::shared_ptr<DfsOWIterator>(nullptr), NodeOneChildVarPredicatesPtr(nullptr));

  std::set<TYPE_ENTITY_LITERAL_ID> children_ids_set;
  std::for_each(child_candidates->cBegin(), child_candidates->cEnd(),
                [&children_ids_set](const std::pair<const TYPE_ENTITY_LITERAL_ID, // main key
                                                    std::shared_ptr<std::vector<TYPE_ENTITY_LITERAL_ID>>> // attached elements
                                    &p) {
                  children_ids_set.insert(p.first);
                });

  // calculate children's scores
  std::shared_ptr<std::map<TYPE_ENTITY_LITERAL_ID, double>> node_score = nullptr;
  if (has_coefficient)
    node_score = GetChildNodeScores(coefficient, children_ids_set, true, nullptr, nullptr, nullptr, dfs_help_info->env);

  // Return OW iterators

#ifdef SHOW_SCORE
  cout<<"var["<<child_var<<"] has no child, constructing OW iterators"<<endl;
#endif
  std::vector<double> children_scores;

#ifdef SHOW_SCORE
  cout<<"parent var["<<parent_id<<"] has "<<parent_child[parent_id].size()<<" child, its OW "<<endl;
#endif
  std::vector<TYPE_ENTITY_LITERAL_ID> children_ids;
  auto ow = make_shared<DfsOWIterator>();
  auto child_it = child_candidates->Begin();
  while (child_it != child_candidates->End()) {
    const auto child_id = child_it->first;
    if (children_ids_set.count(child_id)) {
#ifdef SHOW_SCORE
      cout<<"["<<child_id<<"]"<<" "<<(*node_score)[child_id];
#endif
      children_ids.push_back(child_id);
      if (has_coefficient)
        children_scores.push_back((*node_score)[child_id]);
      child_it++;
    } else
      child_it = child_candidates->Erase(child_it);
  }
#ifdef SHOW_SCORE
  cout<<endl;
      //cout<<parent_id<<"'s OW ["<<child_var<<"]";
#endif
  if (has_coefficient)
    ow->Insert(dfs_help_info->k, children_ids, children_scores);
  else
    ow->Insert(dfs_help_info->k, children_ids);
  ow->SetExhausted(true);
  // estimate_[0] of an ow doesn't matter
  ow->estimate_[0] = ow->pool_.back().cost;
  if (pre_constant && valid_pre_to_num) {
    auto pre_pos = hop_index->GetOffset(parent_id, pre_id);
//    auto pre_pos = node_info.GetPrePosition(pre_id);
    if (pre_pos == static_cast<TYPE_ENTITY_LITERAL_ID>(-1))
      return make_pair(std::shared_ptr<DfsOWIterator>(nullptr), NodeOneChildVarPredicatesPtr(nullptr));
    auto value_startD = D_HOP_LOG * pre_pos;
    // auto value_start = D_HOP_LOG * pre_pos;
    for (unsigned int range_i = 1; range_i < D_HOP_LOG; range_i++) {
      auto range_state = hop_index->mask_[value_startD + range_i];
      if (range_state == RangeState::Exact) {
        ow->estimate_[range_i] = coefficient >= 0 ?
                                 hop_index->min_values_[value_startD + range_i] :
                                 hop_index->max_values_[value_startD + range_i];
        ow->estimate_[range_i] *= coefficient;
      } else
        ow->estimate_[range_i] = ow->estimate_[range_i - 1];
    }
  }
#ifdef ITERATOR_COUNT
  OW_NUM++;
#endif
#ifdef ITERATOR_COUNT
  search_node_count += 1;
#endif
  return make_pair(ow, std::move(child_candidates->contents_));
}

std::pair<std::shared_ptr<DfsOWIterator>, // its OW
NodeOneChildVarPredicatesPtr> // predicate correspond to the OW
DfsUtilCompressedVector::ExploreOWParallel(TYPE_ENTITY_LITERAL_ID parent_id,
                                   int child_var,
                                   const TopKPlanUtil::TreeEdge &tree_edges,
                                   DfsHelpInfo *dfs_help_info, unsigned t_num) {
    auto coefficient_it = dfs_help_info->coefficients->find(dfs_help_info->bgp_query->get_var_name_by_id((child_var)));
    bool has_coefficient = coefficient_it != dfs_help_info->coefficients->end();
    double coefficient = has_coefficient ? (*coefficient_it).second : 0.0;
    auto hop_index = dfs_help_info->hop_index;
    // 这里加上 HopIndex 的判断
    // const auto &node_info = hop_index->GetNodeInfo(parent_id);
    auto pre_constant = tree_edges.predicate_constant_[0];
    auto pre_id = tree_edges.predicate_ids_[0];
    bool valid_pre_to_num = hop_index->IsValidPredicateToNumber(pre_id);
    if (has_coefficient && tree_edges.predicate_ids_.size() == 1 && pre_constant &&
        tree_edges.directions_[0] == TopKPlanUtil::EdgeDirection::OUT && valid_pre_to_num) {
        // Try save time by using hop info
        // auto pre_pos = node_info.GetPrePosition(pre_id);
        auto pre_pos = hop_index->GetOffset(parent_id, pre_id);
        if (pre_pos == static_cast<size_t>(-1))
            return make_pair(std::shared_ptr<DfsOWIterator>(nullptr), NodeOneChildVarPredicatesPtr(nullptr));

        auto value_startD = D_HOP_LOG * pre_pos;
        auto hop1min_value = hop_index->min_values_[value_startD];
        auto hop1max_value = hop_index->max_values_[value_startD];

        // use hop info to fast return an OW,
        // condition below ensures that the OW has only one node
        if (hop_index->mask_[value_startD] == RangeState::Exact) {
            auto ow = make_shared<DfsOWIterator>();
            ow->estimate_[0] = coefficient >= 0 ? hop1min_value : hop1max_value;
            ow->estimate_[0] *= coefficient;
            ow->SetExhausted(true);
            for (unsigned int range_i = 1; range_i < D_HOP_LOG; range_i++) {
                auto range_state = hop_index->mask_[value_startD + range_i];
                if (range_state == RangeState::Exact) {
                    ow->estimate_[range_i] = coefficient >= 0 ?
                                             hop_index->min_values_[value_startD + range_i] :
                                             hop_index->max_values_[value_startD + range_i];
                    ow->estimate_[range_i] *= coefficient;
                } else
                    ow->estimate_[range_i] = ow->estimate_[range_i - 1];
            }
            auto correspond_node = hop_index->corresponding_nodes[pre_pos];
            element e{};
            e.index = 0;
            e.cost = ow->estimate_[0];
            e.node = correspond_node;
            ow->pool_.push_back(e);

            auto ow_predicates = make_shared<NodeOneChildVarPredicates>();
            auto pre_ids = make_shared<OnePointPredicateVec>();
            if (!tree_edges.predicate_constant_[0])
                pre_ids->push_back(tree_edges.predicate_ids_[0]);
            (*ow_predicates)[correspond_node] = pre_ids;
#ifdef ITERATOR_COUNT
            OW_NUM++;
#endif
            return make_pair(ow, std::move(ow_predicates));
        }
        // else go as common
    }

    auto child_candidates = TopKUtil::DfsExtendTreeEdgeParallel(parent_id, child_var, tree_edges, dfs_help_info->env, t_num);

    if (child_candidates == nullptr || child_candidates->Empty())
        return make_pair(std::shared_ptr<DfsOWIterator>(nullptr), NodeOneChildVarPredicatesPtr(nullptr));

    std::set<TYPE_ENTITY_LITERAL_ID> children_ids_set;
    std::for_each(child_candidates->cBegin(), child_candidates->cEnd(),
                  [&children_ids_set](const std::pair<const TYPE_ENTITY_LITERAL_ID, // main key
                          std::shared_ptr<std::vector<TYPE_ENTITY_LITERAL_ID>>> // attached elements
                  &p) {
        children_ids_set.insert(p.first);
    });

    // calculate children's scores
    std::shared_ptr<std::map<TYPE_ENTITY_LITERAL_ID, double>> node_score = nullptr;
    if (has_coefficient)
        node_score = GetChildNodeScores(coefficient, children_ids_set, true, nullptr, nullptr, nullptr, dfs_help_info->env);

    // Return OW iterators

#ifdef SHOW_SCORE
    cout<<"var["<<child_var<<"] has no child, constructing OW iterators"<<endl;
#endif
    std::vector<double> children_scores;

#ifdef SHOW_SCORE
    cout<<"parent var["<<parent_id<<"] has "<<parent_child[parent_id].size()<<" child, its OW "<<endl;
#endif
    std::vector<TYPE_ENTITY_LITERAL_ID> children_ids;
    auto ow = make_shared<DfsOWIterator>();
    auto child_it = child_candidates->Begin();
    while (child_it != child_candidates->End()) {
        const auto child_id = child_it->first;
        if (children_ids_set.count(child_id)) {
#ifdef SHOW_SCORE
            cout<<"["<<child_id<<"]"<<" "<<(*node_score)[child_id];
#endif
            children_ids.push_back(child_id);
            if (has_coefficient)
                children_scores.push_back((*node_score)[child_id]);
            child_it++;
        } else
            child_it = child_candidates->Erase(child_it);
    }
#ifdef SHOW_SCORE
    cout<<endl;
      //cout<<parent_id<<"'s OW ["<<child_var<<"]";
#endif
    if (has_coefficient)
        ow->Insert(dfs_help_info->k, children_ids, children_scores);
    else
        ow->Insert(dfs_help_info->k, children_ids);
    ow->SetExhausted(true);
    // estimate_[0] of an ow doesn't matter
    ow->estimate_[0] = ow->pool_.back().cost;
    if (pre_constant && valid_pre_to_num) {
        auto pre_pos = hop_index->GetOffset(parent_id, pre_id);
        if (pre_pos == static_cast<TYPE_ENTITY_LITERAL_ID>(-1))
            return make_pair(std::shared_ptr<DfsOWIterator>(nullptr), NodeOneChildVarPredicatesPtr(nullptr));
        auto value_startD = D_HOP_LOG * pre_pos;
        // auto value_start = D_HOP_LOG * pre_pos;
        for (unsigned int range_i = 1; range_i < D_HOP_LOG; range_i++) {
            auto range_state = hop_index->mask_[value_startD + range_i];
            if (range_state == RangeState::Exact) {
                ow->estimate_[range_i] = coefficient >= 0 ?
                                         hop_index->min_values_[value_startD + range_i] :
                                         hop_index->max_values_[value_startD + range_i];
                ow->estimate_[range_i] *= coefficient;
            } else
                ow->estimate_[range_i] = ow->estimate_[range_i - 1];
        }
    }
#ifdef ITERATOR_COUNT
    OW_NUM++;
#endif
#ifdef ITERATOR_COUNT
    search_node_count += 1;
#endif
    return make_pair(ow, std::move(child_candidates->contents_));
}

/**
 * extend one edge (and the subtree induced) in the query graph
 * parent - children - descendants
 * This function only deals with a parent - children relation in the query
 * graph. Generate children and the call GenerateFRs to prone the
 * generated candidates, and assemble them as FQ in the end.
 * @param parent_var
 * @param child_var
 * @param parent_var_candidates
 * @param child_tree_node
 * @param env
 * @return each parent id and their children corresponding FRs/OWs
 */
std::map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>>
DfsUtilCompressedVector::GenerateFRs(int child_var, std::shared_ptr<TopKPlanUtil::TreeEdge> &tree_edges_,
                                     std::set<TYPE_ENTITY_LITERAL_ID> &parent_var_candidates,
                                     std::set<TYPE_ENTITY_LITERAL_ID> &deleted_parents,
                                     TopKTreeNode *child_tree_node,
                                     DfsHelpInfo *dfs_help_info) {
#ifdef FQ_COEFFICIENT
  auto coefficient_it = dfs_help_info->coefficients->find(dfs_help_info->bgp_query->get_var_name_by_id(child_var));
  bool has_coefficient = coefficient_it != dfs_help_info->coefficients->end();
  double coefficient = has_coefficient ? (*coefficient_it).second : 0.0;
#endif //FQ_COEFFICIENT
  // record the mapping between parent and children
  // IDListWithAppending not only records the children
  // but also records the edges between them
  std::map<TYPE_ENTITY_LITERAL_ID, shared_ptr<IDListWithAppending> > parent_child;
  std::map<TYPE_ENTITY_LITERAL_ID, std::set<TYPE_ENTITY_LITERAL_ID> > child_parent;

  std::set<TYPE_ENTITY_LITERAL_ID> child_candidates = TopKUtil::ExtendTreeEdge(parent_var_candidates,
                                                                               child_var,
                                                                               deleted_parents,
                                                                               parent_child,
                                                                               child_parent,
                                                                               tree_edges_,
                                                                               dfs_help_info->env);

  // calculate children's scores
  shared_ptr<std::map<TYPE_ENTITY_LITERAL_ID, double>> node_score = nullptr;
#ifdef FQ_COEFFICIENT
  if(has_coefficient)
    node_score = GetChildNodeScores(coefficient,child_candidates,true,&deleted_parents,&parent_child,
                                    &child_parent,dfs_help_info->env);
#endif // FQ_COEFFICIENT
  for (auto deleted_parent : deleted_parents)
    parent_var_candidates.erase(deleted_parent);

  // Return FR iterators
  std::set<TYPE_ENTITY_LITERAL_ID> deleted_children;

  std::vector<std::map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>>> descendents_FRs;
  descendents_FRs.reserve(child_tree_node->descendents_fr_num_);

  std::vector<
      std::map<TYPE_ENTITY_LITERAL_ID, // parent id
               std::pair<std::shared_ptr<DfsOWIterator>, // its OW
                         NodeOneChildVarPredicatesPtr>>> // predicate correspond to the OW
  descendents_OWs;
  descendents_OWs.reserve(child_tree_node->descendents_ow_num_);

  unsigned descendents_num = child_tree_node->descendents_.size();
  size_t function_distinct_level = 0;
  // useful only when root_distinct_level > 0
  auto the_only_fq = static_cast<TYPE_ENTITY_LITERAL_ID>(-1);
  for (unsigned descendent_i = 0; descendent_i < descendents_num; descendent_i++) {
    auto descendent_plan = child_tree_node->descendents_[descendent_i];
    auto &descendent_tree_edges_plan = child_tree_node->tree_edges_[descendent_i];
    auto is_fr = descendent_plan->descendents_.size() != 0;

    if (is_fr) {
      // 判断是走dfs还是bfs
      if (dfs_help_info->max_leaf_distance_[child_var] <= 3) {
        std::map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>> descendent_iterators;
        std::set<TYPE_ENTITY_LITERAL_ID> deleted_child_this_iterator;
        for (auto fq_id : child_candidates) {
          size_t fq_distinct_level = 0;
          size_t fq_uncertain_level = 0;
          auto fr = ExploreFRs(fq_id,
                               descendent_plan->var_id,
                               fq_distinct_level,
                               fq_uncertain_level,
                               *descendent_tree_edges_plan,
                               dfs_help_info);
          // invalid fq
          if (fr == nullptr || fr->Empty()) {
            deleted_child_this_iterator.insert(fq_id);
            continue;
          }
          descendent_iterators[fq_id] = std::move(fr);
          // uncertain level must > distinct level
          if (fq_distinct_level > 0) {
            function_distinct_level = max(function_distinct_level, fq_distinct_level);
            the_only_fq = fq_id;
            break;
          }
        }
        for (auto deleted_child_id : deleted_child_this_iterator) {
          child_candidates.erase(deleted_child_id);
          for (auto parent_id : child_parent[deleted_child_id]) {
            parent_child[parent_id]->Erase(deleted_child_id);
            if (parent_child[parent_id]->MainKeyNum() == 0) {
              deleted_parents.insert(parent_id);
              parent_var_candidates.erase(parent_id);
            }
          }
        }
        descendents_FRs.push_back(std::move(descendent_iterators));
        if (function_distinct_level > 0) {
          // means the fq is the only valid matching
          for (auto deleted_child_id : child_candidates) {
            if (deleted_child_id == the_only_fq)
              continue;
            for (auto parent_id : child_parent[deleted_child_id]) {
              parent_child[parent_id]->Erase(deleted_child_id);
              if (parent_child[parent_id]->MainKeyNum() == 0) {
                deleted_parents.insert(parent_id);
                parent_var_candidates.erase(parent_id);
              }
            }
          }
          child_candidates.clear();
          child_candidates.insert(the_only_fq);
        }
      } else {
        auto descendent_iterators = GenerateFRs(descendent_plan->var_id,
                                                descendent_tree_edges_plan,
                                                child_candidates,
                                                deleted_children,
                                                descendent_plan,
                                                dfs_help_info);
        descendents_FRs.push_back(std::move(descendent_iterators));
      }
    } else {
      std::map<TYPE_ENTITY_LITERAL_ID, // parent id
               std::pair<std::shared_ptr<DfsOWIterator>, // its OW
                         NodeOneChildVarPredicatesPtr>> // predicate correspond to the OW
      descendent_iterators;

      std::set<TYPE_ENTITY_LITERAL_ID> deleted_child_this_iterator;
      for (auto fq_id : child_candidates) {
        size_t ow_distinct_level = 0;
        // in GenerateFRs, this no uncertainty
        size_t ow_uncertain_level = 0;
        auto ow_pair = ExploreOW(fq_id,
                                 descendent_plan->var_id,
                                 ow_distinct_level,
                                 ow_uncertain_level,
                                 *descendent_tree_edges_plan,
                                 dfs_help_info);
        // invalid fq
        if (ow_pair.first == nullptr || ow_pair.first->Empty()) {
          // 修改 deleted_children 相关内容
          deleted_child_this_iterator.insert(fq_id);
          continue;
        }
        descendent_iterators[fq_id] = std::move(ow_pair);
        if (ow_distinct_level > 0) {
          function_distinct_level = max(function_distinct_level, ow_distinct_level);
          the_only_fq = fq_id;
          break;
        }
      }

      for (auto deleted_child_id : deleted_child_this_iterator) {
        child_candidates.erase(deleted_child_id);
        for (auto parent_id : child_parent[deleted_child_id]) {
          parent_child[parent_id]->Erase(deleted_child_id);
          if (parent_child[parent_id]->MainKeyNum() == 0) {
            deleted_parents.insert(parent_id);
            parent_var_candidates.erase(parent_id);
          }
        }
      }
      descendents_OWs.push_back(std::move(descendent_iterators));
      if (function_distinct_level > 0) {
        // means the fq is the only valid matching
        for (auto deleted_child_id : child_candidates) {
          if (deleted_child_id == the_only_fq)
            continue;
          for (auto parent_id : child_parent[deleted_child_id]) {
            parent_child[parent_id]->Erase(deleted_child_id);
            if (parent_child[parent_id]->MainKeyNum() == 0) {
              deleted_parents.insert(parent_id);
              parent_var_candidates.erase(parent_id);
            }
          }
        }
        child_candidates.clear();
        child_candidates.insert(the_only_fq);
      }
    }
  }

  // constructing children' FQs
  auto child_fqs = AssemblingFrOw(child_candidates,
                                  child_var, dfs_help_info->k,
                                  node_score, descendents_FRs, descendents_OWs);

  // calculate which parent to be deleted
  for (auto deleted_child_id : deleted_children) {
    for (auto parent_id : child_parent[deleted_child_id]) {
      auto &children = parent_child[parent_id];
      children->Erase(deleted_child_id);
      if (children->MainKeyNum() == 0) {
        deleted_parents.insert(parent_id);
        parent_var_candidates.erase(parent_id);
      }
    }
  }

  std::map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>> result;

  // constructing parents' FRs
  // also add predicate information into FRs
  for (auto parent_id : parent_var_candidates) {
    auto fr = make_shared<DfsFRIterator>();
    for (auto &child_id_appending_pair : *(parent_child[parent_id])->contents_) {
      auto child_id = child_id_appending_pair.first;
      auto &appending_list = child_id_appending_pair.second;
      fr->Insert(child_id, child_fqs[child_id], appending_list);
    }
    result[parent_id] = fr;
    fr->SetExhausted(false);
    fr->SetNotFullyExplored(false);
    fr->Estimate();
#ifdef ITERATOR_COUNT
    FR_NUM++;
#endif
  }

  return result;

}

tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>>
DfsUtilCompressedVector::GenerateFRsParallel(int child_var, std::shared_ptr<TopKPlanUtil::TreeEdge> &tree_edges_,
                                             std::set<TYPE_ENTITY_LITERAL_ID> &parent_var_candidates,
                                             tbb::concurrent_set<TYPE_ENTITY_LITERAL_ID> &deleted_parents,
                                             TopKTreeNode *child_tree_node,
                                             DfsHelpInfo *dfs_help_info, unsigned t_num) {
#ifdef FQ_COEFFICIENT
    auto coefficient_it = dfs_help_info->coefficients->find(dfs_help_info->bgp_query->get_var_name_by_id(child_var));
  bool has_coefficient = coefficient_it != dfs_help_info->coefficients->end();
  double coefficient = has_coefficient ? (*coefficient_it).second : 0.0;
#endif //FQ_COEFFICIENT
    // record the mapping between parent and children
    // IDListWithAppending not only records the children
    // but also records the edges between them
    tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID, shared_ptr<IDListWithAppending> > parent_child;
    tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID, tbb::concurrent_set<TYPE_ENTITY_LITERAL_ID> > child_parent;

    std::mutex parent_child_mutex; // 需要定义全局mutex

    std::set<TYPE_ENTITY_LITERAL_ID> child_candidates = TopKUtil::ExtendTreeEdgeParallel(parent_var_candidates,
                                                                                 child_var,
                                                                                 parent_child,
                                                                                 child_parent,
                                                                                 tree_edges_,
                                                                                 dfs_help_info->env, t_num);

    // calculate children's scores
    shared_ptr<std::map<TYPE_ENTITY_LITERAL_ID, double>> node_score = nullptr;
#ifdef FQ_COEFFICIENT
    if(has_coefficient)
    node_score = GetChildNodeScores(coefficient,child_candidates,true,&deleted_parents,&parent_child,
                                    &child_parent,dfs_help_info->env);
#endif // FQ_COEFFICIENT

    // Return FR iterators
    tbb::concurrent_set<TYPE_ENTITY_LITERAL_ID> deleted_children;

    std::vector<tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>>> descendents_FRs;
    descendents_FRs.reserve(child_tree_node->descendents_fr_num_);

    std::vector<
            tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID, // parent id
                    std::pair<std::shared_ptr<DfsOWIterator>, // its OW
                            NodeOneChildVarPredicatesPtr>>> // predicate correspond to the OW
    descendents_OWs;
    descendents_OWs.reserve(child_tree_node->descendents_ow_num_);

    unsigned descendents_num = child_tree_node->descendents_.size();

    tbb::global_control global_limit(tbb::global_control::max_allowed_parallelism, t_num);

    for (unsigned descendent_i = 0; descendent_i < descendents_num; descendent_i++) {
        auto descendent_plan = child_tree_node->descendents_[descendent_i];
        auto& descendent_tree_edges_plan = child_tree_node->tree_edges_[descendent_i];
        auto is_fr = !descendent_plan->descendents_.empty();

        if (is_fr) {
            if (dfs_help_info->max_leaf_distance_[child_var] <= 3) {
                tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>> descendent_iterators;
                tbb::concurrent_set<TYPE_ENTITY_LITERAL_ID> deleted_child_this_iterator;
                std::atomic<size_t> atomic_function_distinct_level(0);
                std::atomic<TYPE_ENTITY_LITERAL_ID> atomic_the_only_fq(0);
                std::atomic<bool> break_flag(false);

                tbb::parallel_for_each(child_candidates.begin(), child_candidates.end(),
                                       [&](const auto& fq_id) {
                                           if (break_flag.load()) return;

                                           size_t fq_distinct_level = 0;
                                           size_t fq_uncertain_level = 0;
                                           auto fr = ExploreFRsParallel(fq_id, descendent_plan->var_id, fq_distinct_level,
                                                                fq_uncertain_level, *descendent_tree_edges_plan, dfs_help_info, t_num);

                                           if (fr == nullptr || fr->Empty()) {
                                               deleted_child_this_iterator.insert(fq_id);
                                               return;
                                           }

                                           descendent_iterators.emplace( fq_id, std::move(fr) );

                                           if (fq_distinct_level > 0) {
                                               size_t current_max = atomic_function_distinct_level.load();
                                               while (fq_distinct_level > current_max &&
                                                      !atomic_function_distinct_level.compare_exchange_weak(current_max, fq_distinct_level)) {}
                                               atomic_the_only_fq.store(fq_id);
                                               break_flag.store(true);
                                           }
                                       });

                for (auto deleted_child_id : deleted_child_this_iterator) {
                    child_candidates.erase(deleted_child_id);
                    for (auto parent_id : child_parent[deleted_child_id]) {
//                        std::lock_guard<std::mutex> lock(parent_child_mutex); // 需要互斥锁保护
                        auto& parent_set = parent_child[parent_id];
                        parent_set->Erase(deleted_child_id);
                        if (parent_set->MainKeyNum() == 0) {
                            deleted_parents.insert(parent_id);
                            parent_var_candidates.erase(parent_id);
                        }
                    }
                }

                if (atomic_function_distinct_level > 0) {
                    const TYPE_ENTITY_LITERAL_ID the_only_fq = atomic_the_only_fq.load();
                    tbb::concurrent_vector<TYPE_ENTITY_LITERAL_ID> candidates_to_delete;

                    tbb::parallel_for_each(child_candidates.begin(), child_candidates.end(),
                                           [&](const auto& fq_id) {
                                               if (fq_id != the_only_fq) {
                                                   candidates_to_delete.push_back(fq_id);
                                               }
                                           });

                    for (auto deleted_child_id : candidates_to_delete) {
                        child_candidates.erase(deleted_child_id);
                        for (auto parent_id : child_parent[deleted_child_id]) {
//                            std::lock_guard<std::mutex> lock(parent_child_mutex);
                            auto& parent_set = parent_child[parent_id];
                            parent_set->Erase(deleted_child_id);
                            if (parent_set->MainKeyNum() == 0) {
                                deleted_parents.insert(parent_id);
                                parent_var_candidates.erase(parent_id);
                            }
                        }
                    }
                    child_candidates.clear();
                    child_candidates.insert(the_only_fq);
                }

                descendents_FRs.push_back(std::move(descendent_iterators));
            } else {
                auto descendent_iterators = GenerateFRsParallel(
                        descendent_plan->var_id,
                        descendent_tree_edges_plan,
                        child_candidates,
                        deleted_children,
                        descendent_plan,
                        dfs_help_info,
                        t_num
                );
                descendents_FRs.push_back(std::move(descendent_iterators));
            }
        } else {
            tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID,
                    std::pair<std::shared_ptr<DfsOWIterator>, NodeOneChildVarPredicatesPtr>> descendent_iterators;
            tbb::concurrent_set<TYPE_ENTITY_LITERAL_ID> deleted_child_this_iterator;
            std::atomic<size_t> atomic_function_distinct_level(0);
            std::atomic<TYPE_ENTITY_LITERAL_ID> atomic_the_only_fq(0);
            std::atomic<bool> break_flag(false);

            // 并行处理OW分支
            tbb::parallel_for_each(child_candidates.begin(), child_candidates.end(),
                                   [&](const auto& fq_id) {
                                       if (break_flag.load()) return;

                                       size_t ow_distinct_level = 0;
                                       size_t ow_uncertain_level = 0;
                                       auto ow_pair = ExploreOW(fq_id, descendent_plan->var_id, ow_distinct_level,
                                                                ow_uncertain_level, *descendent_tree_edges_plan, dfs_help_info);

                                       if (ow_pair.first == nullptr || ow_pair.first->Empty()) {
                                           deleted_child_this_iterator.insert(fq_id);
                                           return;
                                       }

                                       descendent_iterators.emplace(fq_id, std::move(ow_pair));

                                       if (ow_distinct_level > 0) {
                                           size_t current_max = atomic_function_distinct_level.load();
                                           while (ow_distinct_level > current_max &&
                                                  !atomic_function_distinct_level.compare_exchange_weak(current_max, ow_distinct_level)) {}
                                           atomic_the_only_fq.store(fq_id);
                                           break_flag.store(true);
                                       }
                                   });

            for (auto deleted_child_id : deleted_child_this_iterator) {
                child_candidates.erase(deleted_child_id);
                for (auto parent_id : child_parent[deleted_child_id]) {
//                    std::lock_guard<std::mutex> lock(parent_child_mutex);
                    auto& parent_set = parent_child[parent_id];
                    parent_set->Erase(deleted_child_id);
                    if (parent_set->MainKeyNum() == 0) {
                        deleted_parents.insert(parent_id);
                        parent_var_candidates.erase(parent_id);
                    }
                }
            }

            if (atomic_function_distinct_level > 0) {
                const TYPE_ENTITY_LITERAL_ID the_only_fq = atomic_the_only_fq.load();
                tbb::concurrent_vector<TYPE_ENTITY_LITERAL_ID> candidates_to_delete;

                tbb::parallel_for_each(child_candidates.begin(), child_candidates.end(),
                                       [&](const auto& fq_id) {
                                           if (fq_id != the_only_fq) {
                                               candidates_to_delete.push_back(fq_id);
                                           }
                                       });

                for (auto deleted_child_id : candidates_to_delete) {
                    child_candidates.erase(deleted_child_id);
                    for (auto parent_id : child_parent[deleted_child_id]) {
//                        std::lock_guard<std::mutex> lock(parent_child_mutex);
                        auto& parent_set = parent_child[parent_id];
                        parent_set->Erase(deleted_child_id);
                        if (parent_set->MainKeyNum() == 0) {
                            deleted_parents.insert(parent_id);
                            parent_var_candidates.erase(parent_id);
                        }
                    }
                }
                child_candidates.clear();
                child_candidates.insert(the_only_fq);
            }
            descendents_OWs.push_back(std::move(descendent_iterators));
        }
    }

    // constructing children' FQs
    auto child_fqs = AssemblingFrOwParallel(child_candidates,
                                    child_var, dfs_help_info->k,
                                    node_score, descendents_FRs, descendents_OWs);

    // calculate which parent to be deleted
    for (auto deleted_child_id : deleted_children) {
        for (auto parent_id : child_parent[deleted_child_id]) {
            auto &children = parent_child[parent_id];
            children->Erase(deleted_child_id);
            if (children->MainKeyNum() == 0) {
                deleted_parents.insert(parent_id);
                parent_var_candidates.erase(parent_id);
            }
        }
    }

    tbb::concurrent_map<TYPE_ENTITY_LITERAL_ID, std::shared_ptr<DfsFRIterator>> result;

    // constructing parents' FRs
    // also add predicate information into FRs
    for (auto parent_id : parent_var_candidates) {
        auto fr = make_shared<DfsFRIterator>();
        for (auto &child_id_appending_pair : *(parent_child[parent_id])->contents_) {
            auto child_id = child_id_appending_pair.first;
            auto &appending_list = child_id_appending_pair.second;
            fr->Insert(child_id, child_fqs[child_id], appending_list);
        }
        result[parent_id] = fr;
        fr->SetExhausted(false);
        fr->SetNotFullyExplored(false);
        fr->Estimate();
#ifdef ITERATOR_COUNT
        FR_NUM++;
#endif
    }

    return result;

}

shared_ptr<DfsFQIterator> DfsUtilCompressedVector::ExploreFQ(TYPE_ENTITY_LITERAL_ID chosen_child,
                                                             int child_var,
                                                             size_t &distinct_level,
                                                             size_t &uncertain_level,
                                                             DfsHelpInfo *dfs_help_info) {
  shared_ptr<DfsFQIterator> fq(nullptr);
  auto node_caches = dfs_help_info->node_caches;

  auto cache_it = node_caches->var_valid_ids[child_var].find(chosen_child);
  if (cache_it != node_caches->var_valid_ids[child_var].end()) {
#ifdef ITERATOR_COUNT
    // FQ_NUM ++;
#endif
    return std::dynamic_pointer_cast<DfsFQIterator>(cache_it->second);
  }
  auto child_tree_node = dfs_help_info->node_plan[child_var];
  unsigned descendents_num = child_tree_node->descendents_.size();

  std::vector<std::shared_ptr<DfsFRIterator>> descendents_FRs;
  std::vector<std::pair<std::shared_ptr<DfsOWIterator>, // its OW
                        NodeOneChildVarPredicatesPtr>> // predicate correspond to the OW
  descendents_OWs;
  for (unsigned descendent_i = 0; descendent_i < descendents_num; descendent_i++) {
    auto descendent_plan = child_tree_node->descendents_[descendent_i];
    auto &descendent_tree_edges_plan = child_tree_node->tree_edges_[descendent_i];
    auto is_fr = descendent_plan->descendents_.size() != 0;
    if (is_fr) {
      size_t fr_distinct_level = 0;
      size_t fr_uncertain_level = 0;
      auto fr = ExploreFRs(chosen_child,
                           descendent_plan->var_id,
                           fr_distinct_level,
                           fr_uncertain_level,
                           *descendent_tree_edges_plan,
                           dfs_help_info);
      // invalid fq
      if (fr == nullptr || fr->Empty()) {
        return fq;
      }
      descendents_FRs.push_back(std::move(fr));
      distinct_level |= fr_distinct_level;
      uncertain_level |= fr_uncertain_level;
    } else {
      size_t ow_distinct_level = 0;
      size_t ow_uncertain_level = 0;
      auto ow_pair = ExploreOW(chosen_child,
                               descendent_plan->var_id,
                               ow_distinct_level,
                               ow_uncertain_level,
                               *descendent_tree_edges_plan,
                               dfs_help_info);
      // invalid fq
      if (ow_pair.first == nullptr || ow_pair.first->Empty()) {
        return fq;
      }
      descendents_OWs.push_back(std::move(ow_pair));
      distinct_level |= ow_distinct_level;
      uncertain_level |= ow_uncertain_level;
    }
  }
  distinct_level = distinct_level > 0 ? distinct_level >> 1 : 0;
  uncertain_level = uncertain_level > 0 ? uncertain_level >> 1 : 0;
  // constructing children' FQs
  fq = AssemblingTheFq(chosen_child, 0.0, child_var, dfs_help_info->k, descendents_FRs, descendents_OWs);
  node_caches->var_valid_ids[child_var][chosen_child] = fq;
  return fq;
}

shared_ptr<DfsFQIterator> DfsUtilCompressedVector::ExploreFQParallel(TYPE_ENTITY_LITERAL_ID chosen_child,
                                                             int child_var,
                                                             size_t &distinct_level,
                                                             size_t &uncertain_level,
                                                             DfsHelpInfo *dfs_help_info, unsigned t_num) {
    auto node_caches = dfs_help_info->node_caches;

    auto cache_it = node_caches->var_valid_ids[child_var].find(chosen_child);
    if (cache_it != node_caches->var_valid_ids[child_var].end()) {
#ifdef ITERATOR_COUNT
        // FQ_NUM ++;
#endif
        return std::dynamic_pointer_cast<DfsFQIterator>(cache_it->second);
    }

    shared_ptr<DfsFQIterator> fq(nullptr);


    auto child_tree_node = dfs_help_info->node_plan[child_var];
    unsigned descendents_num = child_tree_node->descendents_.size();

    std::vector<std::shared_ptr<DfsFRIterator>> descendents_FRs;
    std::vector<std::pair<std::shared_ptr<DfsOWIterator>, // its OW
            NodeOneChildVarPredicatesPtr>> // predicate correspond to the OW
    descendents_OWs;
    for (unsigned descendent_i = 0; descendent_i < descendents_num; descendent_i++) {
        auto descendent_plan = child_tree_node->descendents_[descendent_i];
        auto &descendent_tree_edges_plan = child_tree_node->tree_edges_[descendent_i];
        auto is_fr = descendent_plan->descendents_.size() != 0;
        if (is_fr) {
            size_t fr_distinct_level = 0;
            size_t fr_uncertain_level = 0;
            auto fr = ExploreFRsParallel(chosen_child,
                                 descendent_plan->var_id,
                                 fr_distinct_level,
                                 fr_uncertain_level,
                                 *descendent_tree_edges_plan,
                                 dfs_help_info, t_num);
            // invalid fq
            if (fr == nullptr || fr->Empty()) {
                return fq;
            }
            descendents_FRs.push_back(std::move(fr));
            distinct_level |= fr_distinct_level;
            uncertain_level |= fr_uncertain_level;
        } else {
            size_t ow_distinct_level = 0;
            size_t ow_uncertain_level = 0;
            auto ow_pair = ExploreOW(chosen_child,
                                     descendent_plan->var_id,
                                     ow_distinct_level,
                                     ow_uncertain_level,
                                     *descendent_tree_edges_plan,
                                     dfs_help_info);
            // invalid fq
            if (ow_pair.first == nullptr || ow_pair.first->Empty()) {
                return fq;
            }
            descendents_OWs.push_back(std::move(ow_pair));
            distinct_level |= ow_distinct_level;
            uncertain_level |= ow_uncertain_level;
        }
    }
    distinct_level = distinct_level > 0 ? distinct_level >> 1 : 0;
    uncertain_level = uncertain_level > 0 ? uncertain_level >> 1 : 0;
    // constructing children' FQs
    fq = AssemblingTheFq(chosen_child, 0.0, child_var, dfs_help_info->k, descendents_FRs, descendents_OWs);
    node_caches->var_valid_ids[child_var][chosen_child] = fq;
    return fq;
}

/**
 * Explore a path, If the first child not have enough information,
 * explore another, in the worst case, explore all children
 * @return if this id is not valid, return an empty map
 */
std::shared_ptr<DfsFRIterator>
DfsUtilCompressedVector::ExploreFRs(int parent_id,
                                    int child_var,
                                    size_t &distinct_level,
                                    size_t &uncertain_level,
                                    const TopKPlanUtil::TreeEdge &tree_edges_,
                                    DfsHelpInfo *dfs_help_info) {
  auto r = std::shared_ptr<DfsFRIterator>(nullptr);
#ifdef FQ_COEFFICIENT
  auto coefficient_it = dfs_help_info->coefficients->find(dfs_help_info->bgp_query->get_var_name_by_id(child_var));
  bool has_coefficient = coefficient_it != dfs_help_info->coefficients->end();
  double coefficient = has_coefficient ? (*coefficient_it).second : 0.0;
#endif
  // record the mapping between parent and children
  // IDListWithAppending not only records the children
  // but also records the edges between them
  auto children_predicates = TopKUtil::DfsExtendTreeEdge(parent_id, child_var,
                                                         tree_edges_, dfs_help_info->env);
  if (children_predicates == nullptr || children_predicates->Empty()) {
    return r;
  }

//#ifdef ITERATOR_COUNT
//    search_node_count += children_predicates->Size();
//#endif

  distinct_level = 0;
  uncertain_level = -1;

  TYPE_ENTITY_LITERAL_ID chosen_child;
  shared_ptr<DfsFQIterator> fq(nullptr);
  bool success_found = false;
  auto fq_it = children_predicates->Begin();
  // Found One
  // The End Point:
  //     1. find a distinct one
  //     2. find one that eliminates the uncertainty
  while (fq_it != children_predicates->End()) {
    size_t child_distinct_level = 0;
    size_t child_uncertain_level = 0;
    chosen_child = fq_it->first;
    fq = ExploreFQ(chosen_child, child_var, child_distinct_level, child_uncertain_level, dfs_help_info);

//#ifdef ITERATOR_COUNT
//    search_node_count += 1;
//#endif

    if (fq == nullptr)
      fq_it = children_predicates->Erase(fq_it);
    else {
      // successfully found
      if (r == nullptr)
        r = make_shared<DfsFRIterator>();
      r->Insert(chosen_child, fq, fq_it->second);
      fq_it = children_predicates->Erase(fq_it);

      // update the estimate info
      for (int estimate_pos = 0; estimate_pos < D_HOP_LOG; estimate_pos++) {
        auto mask = (0x1) << estimate_pos;
        // no uncertainty
        if ((child_uncertain_level & mask) == 0) {
          // no estimate before
          if (uncertain_level & mask)
            r->estimate_[estimate_pos] = fq->estimate_[estimate_pos];
          else
            r->estimate_[estimate_pos] = std::min(r->estimate_[estimate_pos], fq->estimate_[estimate_pos]);
          r->has_estimated_ = true;
        } else
          break;
      }
      distinct_level = child_distinct_level | distinct_level;
      uncertain_level = child_uncertain_level & uncertain_level;
      // 1. find a distinct one
      // 2. find one that eliminates the uncertainty
      if (((uncertain_level & 0x1) == 0) || distinct_level > 0) {
        break;
      }
    }
  }
  if (r == nullptr)
    return r;

  if (distinct_level > 0) {
    children_predicates->OnlyRemain(chosen_child);
  }

  // add the remaining ids
  r->SetUnexploredFqInfo(children_predicates);
  r->Estimate();
#ifdef ITERATOR_COUNT
  FR_NUM++;
#endif
//#ifdef ITERATOR_COUNT
//    search_node_count += 1;
//#endif
  return r;
}

std::shared_ptr<DfsFRIterator>
DfsUtilCompressedVector::ExploreFRsParallel(int parent_id,
                                    int child_var,
                                    size_t &distinct_level,
                                    size_t &uncertain_level,
                                    const TopKPlanUtil::TreeEdge &tree_edges_,
                                    DfsHelpInfo *dfs_help_info, unsigned t_num) {
    auto r = std::shared_ptr<DfsFRIterator>(nullptr);
#ifdef FQ_COEFFICIENT
    auto coefficient_it = dfs_help_info->coefficients->find(dfs_help_info->bgp_query->get_var_name_by_id(child_var));
  bool has_coefficient = coefficient_it != dfs_help_info->coefficients->end();
  double coefficient = has_coefficient ? (*coefficient_it).second : 0.0;
#endif
    // record the mapping between parent and children
    // IDListWithAppending not only records the children
    // but also records the edges between them
    auto children_predicates = TopKUtil::DfsExtendTreeEdgeParallel(parent_id, child_var,
                                                           tree_edges_, dfs_help_info->env, t_num);
    if (children_predicates == nullptr || children_predicates->Empty()) {
        return r;
    }
    r = make_shared<DfsFRIterator>();

//#ifdef ITERATOR_COUNT
//    search_node_count += children_predicates->Size();
//#endif

    distinct_level = 0;
    uncertain_level = -1;

    TYPE_ENTITY_LITERAL_ID chosen_child;
    shared_ptr<DfsFQIterator> fq(nullptr);
    bool success_found = false;
    // Found One
    // The End Point:
    //     1. find a distinct one
    //     2. find one that eliminates the uncertainty
    bool flag = false;
    tbb::concurrent_vector<TYPE_ENTITY_LITERAL_ID> delete_child_ids;
#pragma omp parallel num_threads(t_num)
    {
#pragma omp single
        for (auto fq_it = children_predicates->Begin(); fq_it != children_predicates->End(); fq_it++) {
#pragma omp task firstprivate(fq_it) shared(flag) untied
            {
                bool local_flag;
#pragma omp atomic read
                local_flag = flag;
                if (!local_flag) {
                    size_t child_distinct_level = 0;
                    size_t child_uncertain_level = 0;
                    chosen_child = fq_it->first;
                    fq = ExploreFQParallel(chosen_child, child_var, child_distinct_level, child_uncertain_level, dfs_help_info, t_num);

//#ifdef ITERATOR_COUNT
//    search_node_count += 1;
//#endif

                    if (fq == nullptr) {
                        delete_child_ids.push_back(chosen_child);
                    } else {
                        // successfully found
                        r->Insert(chosen_child, fq, fq_it->second);
                        delete_child_ids.push_back(chosen_child);

                        // update the estimate info
                        for (int estimate_pos = 0; estimate_pos < D_HOP_LOG; estimate_pos++) {
                            auto mask = (0x1) << estimate_pos;
                            // no uncertainty
                            if ((child_uncertain_level & mask) == 0) {
                                // no estimate before
                                if (uncertain_level & mask)
                                    r->estimate_[estimate_pos] = fq->estimate_[estimate_pos];
                                else
                                    r->estimate_[estimate_pos] = std::min(r->estimate_[estimate_pos],
                                                                          fq->estimate_[estimate_pos]);
                                r->has_estimated_ = true;
                            } else
                                break;
                        }
                        distinct_level = child_distinct_level | distinct_level;
                        uncertain_level = child_uncertain_level & uncertain_level;
                        // 1. find a distinct one
                        // 2. find one that eliminates the uncertainty
                        if (((uncertain_level & 0x1) == 0) || distinct_level > 0) {
#pragma omp atomic write
                            flag = true;
                        }
                    }
                }
            }
        }
    }

    for (auto delete_child_id : delete_child_ids) {
        children_predicates->Erase(delete_child_id);
    }

    if (r->QueueEmpty())
        return nullptr;

    if (distinct_level > 0) {
        children_predicates->OnlyRemain(chosen_child);
    }

    // add the remaining ids
    r->SetUnexploredFqInfo(children_predicates);
    r->Estimate();
#ifdef ITERATOR_COUNT
    FR_NUM++;
#endif
//#ifdef ITERATOR_COUNT
//    search_node_count += 1;
//#endif
    return r;
}



std::unique_ptr<DfsSubspace> DfsUtilCompressedVector::WrapStartSpace(DfsFRIterator* root_fr) {
  auto root_space = std::unique_ptr<DfsSubspace>(new DfsSubspace);
  if (!root_fr->pool_.empty()) {
    root_space->best_score_ = root_fr->pool_[0].cost;
  } else if (!root_fr->Exhausted()) {
    root_fr->Estimate();
    root_space->best_score_ = root_fr->estimate_[0];
  } else {
    root_space->best_score_ = 0;
  }
  root_space->one_node_space_.clear();
  root_space->fq_stack_.clear();
  root_space->iterate_times_.clear();
  root_space->end_node_ = root_fr;
  return root_space;
}

std::shared_ptr<std::vector<TYPE_ENTITY_LITERAL_ID>>
DfsUtilCompressedVector::Divide(unsigned int k,
                                 const std::unique_ptr<DfsSubspace>& s_ptr,
                                 DfsSpaceHeap* collection) {
  auto result_record = make_shared<std::vector<TYPE_ENTITY_LITERAL_ID>>(s_ptr->one_node_space_);
  auto& end_node = s_ptr->end_node_;
  if (end_node && !end_node->pool_.empty()) {
    end_node->MergeUpSubSpace(k, s_ptr->best_score_, *result_record, s_ptr->fq_stack_, s_ptr->iterate_times_, collection);
  }
  return result_record;
}
