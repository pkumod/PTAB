
#include "DfsFQIterator.h"
#include "DfsFRIterator.h"
#include "DfsOWIterator.h"
#include "DfsUtil.h"
/**
 * It's a complicated task
 * Using heap to prune twig
 * @param k
 */
void DfsFRIterator::TryGetNext(DfsHelpInfo* dfs_help_info)
{
  if(this->not_fully_explored_)
  {
    this->ExploreAllDescendents(dfs_help_info);
    this->not_fully_explored_ = false;
  }

  // fully explored
  while(!queue_.empty())
  {
    auto min_e = this->queue_.popMin();
    auto node_id = min_e.node;
    auto index = min_e.index;
    // auto &fq = this->fqs_map_[node_id];
    auto &fq = min_e.fq_;
    auto &predicates = min_e.predicates_;
    // If we already find one exact match, then we happily return the result
    if(min_e.value_type==DfsValue::Exact)
    {
      this->pool_.push_back(element{.node = node_id, .index = index, .cost = min_e.cost});
      this->fqs_.push_back(min_e.fq_);
      this->predicates_vec.push_back(min_e.predicates_);
      auto next_index = index + 1;
      // If the fq
      if(fq->pool_.size() > next_index)
      {
        this->queue_.push(DfsFrElement{.node=node_id,
            .index= next_index,
            .value_type=DfsValue::Exact,
            .cost = fq->pool_[next_index].cost,
            .fq_ = fq,
            .predicates_ = predicates});
      }
      else if(fq->pool_.size() == next_index &&  !fq->Exhausted())
      {
        this->queue_.push(DfsFrElement{.node=node_id,
            .index=next_index,
            .value_type=DfsValue::Range,
            .cost = fq->estimate_[0],
            .fq_ = fq,
            .predicates_ = predicates});
      }
      if(this->queue_.empty())
        this->SetExhausted(true);
      return;
    }
    // If it is a range match, try to explore it
    if (fq->pool_.size() < index + 1)
      fq->TryGetNext(dfs_help_info);
    // successfully find one, add to the queue
    if(fq->pool_.size() >= index + 1)
    {
      this->queue_.push(DfsFrElement{.node=node_id,
          .index=index,
          .value_type=DfsValue::Exact,
          .cost = fq->pool_[index].cost,
          .fq_ = fq,
          .predicates_ = predicates});
    }
  }

  if(this->queue_.empty())
    this->SetExhausted(true);
  else// because the pool size increase, the 'estimate' should be updated
    this->estimate_[0] = this->queue_.findMin().cost;
  // If we explore all element in queue, then return
  return;

}

/**
 * Insert One FQ iterator into the FR
 * @param k
 * @param fq_pointer
 */
void DfsFRIterator::Insert(TYPE_ENTITY_LITERAL_ID fq_id,
                           std::shared_ptr<DfsList> fq_pointer,
                           OnePointPredicatePtr predicates_vec) {
  DfsFrElement e{.node=fq_id, .index=0};
  if (fq_pointer->pool_.empty()) {
    e.cost = fq_pointer->estimate_[0];
    e.value_type = DfsValue::Range;
  } else {
    e.cost = fq_pointer->pool_[0].cost;
    e.value_type = DfsValue::Exact;
  }
  e.fq_ = std::move(fq_pointer);
  e.predicates_ = std::move(predicates_vec);
  queue_.push(e);
}

/**
 *
 * @param i_th
 * @param record
 * @param predicate_information not used, because FR itself saves the information
 */
void DfsFRIterator::GetResult(int i_th, std::shared_ptr<std::vector<TYPE_ENTITY_LITERAL_ID>> record,
                              NodeOneChildVarPredicatesPtr predicate_information) {
  auto fq = this->pool_[i_th];
  auto fq_i_th = fq.index;
  auto fq_id = fq.node;
  auto fq_pointer = this->fqs_[i_th];
  // auto fq_pointer = this->fqs_map_[fq_id];
  if(this->predicates_vec[i_th] != nullptr)
    for (auto pre_id:*this->predicates_vec[i_th])
      record->push_back(pre_id);
//  if(this->type_predicates_->find(fq_id)!=this->type_predicates_->end()) {
//    auto predicates = (*this->type_predicates_)[fq_id];
//    for (auto pre_id:*predicates)
//      record->push_back(pre_id);
//  }
  fq_pointer->GetResult(fq_i_th,record);
}


DfsFRIterator::DfsFRIterator() {
  // this->type_predicates_=std::make_shared<NodeOneChildVarPredicates>();
}

void DfsFRIterator::Estimate() {
  // the 'this->estimate_' vector has been calculated already
  if(this->has_estimated_)
    return;
  const auto & min_e = this->queue_.findMin();
  // const auto& fq = this->fqs_map_[min_e.node];
  auto &min_fq = min_e.fq_;
  min_fq->Estimate();
  std::copy_n(min_fq->estimate_, D_HOP_LOG, this->estimate_);
}


void DfsFRIterator::ExploreAllDescendents(DfsHelpInfo* dfs_help_info) {
  int fq_var_id;
  //fq_var_id = this->fqs_map_.begin()->second->GetVarId();
  if(!this->queue_.empty())
  {
    fq_var_id = this->queue_.findMin().fq_->GetVarId();
  }
  else if(!this->fqs_.empty())
    fq_var_id = this->fqs_[0]->GetVarId();
  else
    return;

  auto fq_it = this->unexplored_fqs_->Begin();
  while(fq_it !=  this->unexplored_fqs_->End()) {
    auto chosen_id_to_explore = fq_it->first;
    size_t useless_distinct_level = 0;
    size_t useless_uncertain_level = 0;
    auto fq = DfsUtilCompressedVector::ExploreFQ(chosen_id_to_explore,
                                                 fq_var_id,
                                                 useless_distinct_level,
                                                 useless_uncertain_level,
                                                 dfs_help_info);
    if (fq != nullptr) this->Insert(chosen_id_to_explore, fq, fq_it->second);

    fq_it = this->unexplored_fqs_->Erase(fq_it);
  }
  this->Estimate();
}

void DfsFRIterator::SplitIntoTwoSpace(unsigned int k,
                                      double space_best_score,
                                      std::vector<TYPE_ENTITY_LITERAL_ID> &record,
                                      std::deque<std::shared_ptr<DfsFQIterator>> &fq_stack,
                                      std::deque<unsigned int> &iterate_times,
                                      DfsSpaceHeap *collection) {
  if (this->pool_.empty() && this->queue_.empty()) return;

  auto top_id = this->pool_.empty() ? this->queue_.findMin().node : this->pool_[0].node;
  auto top_cost = this->pool_.empty() ? this->queue_.findMin().cost : this->pool_[0].cost;
  auto remaining_cost = space_best_score - top_cost;

  auto top_fr = std::make_shared<DfsFRIterator>();
  auto the_other_fr = std::make_shared<DfsFRIterator>();

  size_t top_idx = 0;
  for (size_t i = 0; i < this->fqs_.size(); i++) {
    auto fq_id = (i < this->predicates_vec.size() && this->predicates_vec[i]) ?
                 this->pool_[i].node : this->pool_[i].node;
    if (fq_id == top_id) {
      top_idx = i;
      break;
    }
  }

  if (!this->pool_.empty()) {
    auto fq_pointer = this->fqs_[top_idx];
    auto predicates = this->predicates_vec[top_idx];
    top_fr->Insert(top_id, fq_pointer, predicates);
  } else if (!this->queue_.empty()) {
    auto min_e = this->queue_.findMin();
    top_fr->Insert(min_e.node, min_e.fq_, min_e.predicates_);
  }

  bool the_other_empty = true;
  for (size_t i = 0; i < this->fqs_.size(); i++) {
    if (i == top_idx) continue;
    auto fq_id = this->pool_[i].node;
    the_other_fr->Insert(fq_id, this->fqs_[i], this->predicates_vec[i]);
    the_other_empty = false;
  }

  if (!the_other_empty && !the_other_fr->pool_.empty()) {
    auto new_sub_space = std::unique_ptr<DfsSubspace>(new DfsSubspace);
    new_sub_space->fq_stack_ = fq_stack;
    new_sub_space->iterate_times_ = iterate_times;
    new_sub_space->end_node_ = the_other_fr.get();
    new_sub_space->one_node_space_ = record;
    new_sub_space->best_score_ = remaining_cost + the_other_fr->pool_[0].cost;
    collection->push(std::move(new_sub_space));
  }

  if (!top_fr->pool_.empty()) {
    auto fq_id = top_fr->pool_[0].node;
    auto fq_pointer = top_fr->fqs_[0];
    auto predicates = top_fr->predicates_vec[0];
    if (predicates != nullptr) {
      for (auto pre_id : *predicates)
        record.push_back(pre_id);
    }
    fq_pointer->SplitIntoTwoSpace(k, space_best_score, record, fq_stack, iterate_times, collection);
  }
}

void DfsFRIterator::MergeUpSubSpace(unsigned int k,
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
