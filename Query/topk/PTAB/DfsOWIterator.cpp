
#include "DfsFQIterator.h"
#include "DfsOWIterator.h"

void DfsOWIterator::TryGetNext(DfsHelpInfo *dfs_help_info) {
//#ifdef ITERATOR_COUNT
//  search_node_count += 1;
//#endif
  return;
}

void DfsOWIterator::Insert(unsigned int k,
                           const std::vector<TYPE_ENTITY_LITERAL_ID> &ids,
                           const std::vector<double> &scores) {
  struct ScorePair {
    TYPE_ENTITY_LITERAL_ID id;
    double cost;
    bool operator<(const ScorePair &other) const { return this->cost < other.cost; };
  };
  std::vector<ScorePair> ranks;
  this->pool_.reserve(k);
  ranks.reserve(ids.size());
  for (unsigned int i = 0; i < ids.size(); i++)
    ranks.push_back(ScorePair{ids[i], scores[i]});
  std::sort(ranks.begin(), ranks.end());
  for (unsigned int i = 0; i < k && i < ranks.size(); i++) {
    element e{};
    e.index = i;
    e.cost = ranks[i].cost;
    e.node = ranks[i].id;
    this->pool_.push_back(e);
  }
  this->SetExhausted(true);
}

/**
 * Default score : 0.0
 * @param ids
 */
void DfsOWIterator::Insert(unsigned int k, const std::vector<TYPE_ENTITY_LITERAL_ID> &ids) {
  pool_.reserve(k);
  for (unsigned int i = 0; i < k && i < ids.size(); i++) {
    element e{};
    e.index = i;
    e.cost = 0.0;
    e.node = ids[i];
    this->pool_.push_back(e);
  }
  this->SetExhausted(true);
}

void DfsOWIterator::GetResult(int i_th, std::shared_ptr<std::vector<TYPE_ENTITY_LITERAL_ID>> record,
                              NodeOneChildVarPredicatesPtr predicate_information) {
  auto &i_th_element = this->pool_[i_th];
  auto node_id = i_th_element.node;
  auto predicates = (*predicate_information)[node_id];
  for(auto predicate_id:*predicates)
    record->push_back(predicate_id);
  record->push_back(node_id);
}

void DfsOWIterator::SplitIntoTwoSpace(unsigned int k,
                                      double space_best_score,
                                      std::vector<TYPE_ENTITY_LITERAL_ID> &record,
                                      std::deque<std::shared_ptr<DfsFQIterator>> &fq_stack,
                                      std::deque<unsigned int> &iterate_times,
                                      DfsSpaceHeap *collection) {
  if (this->pool_.empty()) return;

  auto top_cost_ = this->pool_[0].cost;
  auto remaining_cost = space_best_score - top_cost_;

  if (this->pool_.size() > 1) {
    auto the_other_ow = std::make_shared<DfsOWIterator>();
    for (unsigned int i = 1; i < this->pool_.size(); i++) {
      element e{};
      e.index = i - 1;
      e.cost = this->pool_[i].cost;
      e.node = this->pool_[i].node;
      the_other_ow->pool_.push_back(e);
    }
    the_other_ow->SetExhausted(true);

    auto new_sub_space = std::unique_ptr<DfsSubspace>(new DfsSubspace);
    new_sub_space->fq_stack_ = fq_stack;
    new_sub_space->iterate_times_ = iterate_times;
    new_sub_space->end_node_ = the_other_ow.get();
    new_sub_space->one_node_space_ = record;
    new_sub_space->best_score_ = remaining_cost + the_other_ow->pool_[0].cost;
    collection->push(std::move(new_sub_space));
  }
  record.push_back(this->pool_[0].node);
}

void DfsOWIterator::MergeUpSubSpace(unsigned int k,
                                    double space_best_score,
                                    std::vector<TYPE_ENTITY_LITERAL_ID> &record,
                                    std::deque<std::shared_ptr<DfsFQIterator>> &fq_stack,
                                    std::deque<unsigned int> &iterate_times,
                                    DfsSpaceHeap *collection) {
  this->SplitIntoTwoSpace(k, space_best_score, record, fq_stack, iterate_times, collection);
  if (!fq_stack.empty()) {
    auto &back_fq = fq_stack.back();
    back_fq->MergeUpSubSpace(k, space_best_score, record, fq_stack, iterate_times, collection);
  }
}