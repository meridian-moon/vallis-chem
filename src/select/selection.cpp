/**
 * @file selection.cpp
 * @brief Selection implementation.
 */

#include "vallis/chem/select/selection.h"
#include "vallis/chem/select/detail/parser.h"

#include <algorithm>

namespace vallis::chem::select {

namespace detail {

/**
 * @brief Internal predicate that always returns true.
 *
 * Used as the default root predicate for empty selections,
 * effectively selecting all atoms.
 */
class TruePredicate : public Predicate {
public:
    bool Evaluate(Context&, const OEChem::OEAtomBase&) const override {
        return true;
    }
    [[nodiscard]] std::string ToCanonical() const override { return "all"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::ALL_MATCH; }
};

}  // namespace detail

/// PIMPL implementation holding the root predicate
struct Selection::Impl {
    Predicate::Ptr root;

    Impl() : root(std::make_shared<detail::TruePredicate>()) {}
    explicit Impl(Predicate::Ptr r) : root(std::move(r)) {}
};

Selection Selection::Parse(const std::string& sele) {
    if (sele.empty()) {
        return {};  // Empty string = select all
    }
    const auto root = detail::parse_selection(sele);
    return Selection(root);
}

Selection::Selection() : pimpl_(std::make_unique<Impl>()) {}

Selection::Selection(Predicate::Ptr root)
    : pimpl_(std::make_unique<Impl>(std::move(root))) {}

Selection::Selection(const Selection& other)
    : pimpl_(std::make_unique<Impl>(*other.pimpl_)) {}

Selection::Selection(Selection&& other) noexcept = default;

Selection& Selection::operator=(const Selection& other) {
    if (this != &other) {
        pimpl_ = std::make_unique<Impl>(*other.pimpl_);
    }
    return *this;
}

Selection& Selection::operator=(Selection&& other) noexcept = default;

Selection::~Selection() = default;

std::string Selection::ToCanonical() const {
    return pimpl_->root->ToCanonical();
}

namespace {
/**
 * @brief Recursively search predicate tree for a specific type.
 *
 * @param pred Root of subtree to search.
 * @param type Target predicate type.
 * @return true if any predicate in the subtree has the target type.
 */
bool contains_predicate_recursive(const Predicate& pred, const PredicateType type) {
    if (pred.Type() == type) {
        return true;
    }
    const auto& children = pred.Children();
    return std::any_of(children.begin(), children.end(),
        [type](const auto& child) { return contains_predicate_recursive(*child, type); });
}
}  // namespace

bool Selection::ContainsPredicate(const PredicateType type) const {
    return contains_predicate_recursive(*pimpl_->root, type);
}

const Predicate& Selection::Root() const {
    return *pimpl_->root;
}

bool Selection::IsEmpty() const {
    return pimpl_->root->Type() == PredicateType::ALL_MATCH;
}

}  // namespace vallis::chem::select
