/**
 * @file parser.cpp
 * @brief PEGTL-based selection parser implementation.
 *
 * This file implements the grammar and actions for parsing PyMOL-style
 * selection strings into predicate trees. The parser uses operator
 * precedence: NOT > AND > OR > XOR.
 */

#include "vallis/chem/select/detail/parser.h"
#include "vallis/chem/select/detail/predicates/atom_property_predicates.h"
#include "vallis/chem/select/detail/predicates/atom_type_predicates.h"
#include "vallis/chem/select/detail/predicates/component_predicates.h"
#include "vallis/chem/select/detail/predicates/distance_predicates.h"
#include "vallis/chem/select/detail/predicates/expansion_predicates.h"
#include "vallis/chem/select/detail/predicates/logical_predicates.h"
#include "vallis/chem/select/detail/predicates/name_predicate.h"
#include "vallis/chem/select/detail/predicates/secondary_structure_predicates.h"
#include "vallis/chem/select/error.h"

#include <cmath>
#include <limits>
#include <optional>
#include <stack>
#include <stdexcept>
#include <tao/pegtl.hpp>

// CMake compiles this file alone with TAO_PEGTL_NAMESPACE=vallis_select_pegtl
// so PEGTL 3 stays out of tao::pegtl, where gemmi's bundled PEGTL 2 lives in
// the same library. The assert catches a build that picks up PEGTL 2 headers.
static_assert(TAO_PEGTL_VERSION_MAJOR == 3, "the selection grammar requires PEGTL 3");

namespace pegtl = TAO_PEGTL_NAMESPACE;

namespace vallis::chem::select::detail {

// ============================================================================
// Grammar Rules
// ============================================================================
namespace Grammar {

// Whitespace handling
struct ws : pegtl::star<pegtl::space> {};
struct ws_required : pegtl::plus<pegtl::space> {};

// Pattern matching for names and residues
struct glob_char : pegtl::sor<pegtl::alnum, pegtl::one<'*', '?', '_', '-'>> {};
struct glob_pattern : pegtl::plus<glob_char> {};
struct quoted_string
    : pegtl::seq<pegtl::one<'"'>, pegtl::star<pegtl::not_one<'"'>>, pegtl::one<'"'>> {};
struct value : pegtl::sor<quoted_string, glob_pattern> {};
struct value_list : pegtl::list<value, pegtl::one<'+'>> {};

// Property keywords (case-insensitive)
struct kw_name : TAO_PEGTL_ISTRING("name") {};
struct kw_resn : TAO_PEGTL_ISTRING("resn") {};
struct kw_resi : TAO_PEGTL_ISTRING("resi") {};
struct kw_chain : TAO_PEGTL_ISTRING("chain") {};
struct kw_elem : TAO_PEGTL_ISTRING("elem") {};
struct kw_index : TAO_PEGTL_ISTRING("index") {};
struct kw_id : pegtl::sor<TAO_PEGTL_ISTRING("serial"), TAO_PEGTL_ISTRING("id")> {};
struct kw_alt : TAO_PEGTL_ISTRING("alt") {};
struct kw_b : pegtl::sor<TAO_PEGTL_ISTRING("bfactor"), TAO_PEGTL_ISTRING("b")> {};
struct kw_frag : pegtl::sor<TAO_PEGTL_ISTRING("fragment"), TAO_PEGTL_ISTRING("frag")> {};

// Logical operators
struct kw_and : TAO_PEGTL_ISTRING("and") {};
struct kw_or : TAO_PEGTL_ISTRING("or") {};
struct kw_not : TAO_PEGTL_ISTRING("not") {};
struct kw_xor : TAO_PEGTL_ISTRING("xor") {};

// Special keywords
struct kw_all : TAO_PEGTL_ISTRING("all") {};
struct kw_none : TAO_PEGTL_ISTRING("none") {};

// Component keywords
struct kw_protein : TAO_PEGTL_ISTRING("protein") {};
struct kw_ligand : pegtl::sor<TAO_PEGTL_ISTRING("ligand"), TAO_PEGTL_ISTRING("lig")> {};
struct kw_water : TAO_PEGTL_ISTRING("water") {};
struct kw_solvent : TAO_PEGTL_ISTRING("solvent") {};
struct kw_organic : TAO_PEGTL_ISTRING("organic") {};
struct kw_backbone : pegtl::sor<TAO_PEGTL_ISTRING("backbone"), TAO_PEGTL_ISTRING("bb")> {};
struct kw_sidechain : pegtl::sor<TAO_PEGTL_ISTRING("sidechain"), TAO_PEGTL_ISTRING("sc")> {};
struct kw_metal : pegtl::sor<TAO_PEGTL_ISTRING("metals"), TAO_PEGTL_ISTRING("metal")> {};
struct kw_capping : pegtl::sor<TAO_PEGTL_ISTRING("capping"), TAO_PEGTL_ISTRING("caps")> {};

// Atom type keywords (order matters for disambiguation)
struct kw_heavy : TAO_PEGTL_ISTRING("heavy") {};
struct kw_polar_hydrogen
    : pegtl::sor<TAO_PEGTL_ISTRING("polar_hydrogens"), TAO_PEGTL_ISTRING("polar_hydrogen"),
                 TAO_PEGTL_ISTRING("polarh")> {};
struct kw_nonpolar_hydrogen
    : pegtl::sor<TAO_PEGTL_ISTRING("nonpolar_hydrogens"), TAO_PEGTL_ISTRING("nonpolar_hydrogen"),
                 TAO_PEGTL_ISTRING("apolarh")> {};
struct kw_hydrogen : pegtl::sor<TAO_PEGTL_ISTRING("hydrogen"), TAO_PEGTL_ISTRING("h")> {};

// Numeric patterns
struct number : pegtl::plus<pegtl::digit> {};
struct range : pegtl::seq<number, pegtl::one<'-'>, number> {};
struct float_num : pegtl::seq<pegtl::plus<pegtl::digit>,
                              pegtl::opt<pegtl::seq<pegtl::one<'.'>, pegtl::star<pegtl::digit>>>> {
};

// Float value for property comparisons (no leading minus sign)
struct prop_float : pegtl::seq<pegtl::plus<pegtl::digit>,
                               pegtl::opt<pegtl::seq<pegtl::one<'.'>, pegtl::star<pegtl::digit>>>> {
};
struct float_range : pegtl::seq<prop_float, pegtl::one<'-'>, prop_float> {};

// Distance and expansion keywords
struct kw_around : TAO_PEGTL_ISTRING("around") {};
struct kw_expand : TAO_PEGTL_ISTRING("expand") {};
struct kw_beyond : TAO_PEGTL_ISTRING("beyond") {};
struct kw_byres : TAO_PEGTL_ISTRING("byres") {};
struct kw_bychain : TAO_PEGTL_ISTRING("bychain") {};

// Secondary structure keywords
struct kw_helix : TAO_PEGTL_ISTRING("helix") {};
struct kw_sheet : TAO_PEGTL_ISTRING("sheet") {};
struct kw_turn : TAO_PEGTL_ISTRING("turn") {};
struct kw_loop : TAO_PEGTL_ISTRING("loop") {};

// Comparison operators
struct comp_ge : pegtl::string<'>', '='> {};
struct comp_le : pegtl::string<'<', '='> {};
struct comp_gt : pegtl::one<'>'> {};
struct comp_lt : pegtl::one<'<'> {};
struct comp_op : pegtl::sor<comp_ge, comp_le, comp_gt, comp_lt> {};

// Atomic patterns
struct element_symbol : pegtl::seq<pegtl::alpha, pegtl::opt<pegtl::alpha>> {};
// ChainPredicate::ToCanonical() leaves out the quotes of an ID that chain_name accepts.
struct chain_name
    : pegtl::seq<pegtl::alnum, pegtl::star<pegtl::sor<pegtl::alnum, pegtl::one<'_', '-'>>>> {};
struct chain_id : pegtl::sor<quoted_string, chain_name> {};
struct alt_id : pegtl::alpha {};

// Property specifiers with values
struct name_spec : pegtl::seq<kw_name, ws_required, value_list> {};
struct resn_spec : pegtl::seq<kw_resn, ws_required, value_list> {};
struct resi_comp_spec : pegtl::seq<kw_resi, ws_required, comp_op, ws, number> {};
struct resi_range_spec : pegtl::seq<kw_resi, ws_required, range> {};
struct resi_exact_spec : pegtl::seq<kw_resi, ws_required, number> {};
struct resi_spec : pegtl::sor<resi_comp_spec, resi_range_spec, resi_exact_spec> {};
struct chain_spec : pegtl::seq<kw_chain, ws_required, chain_id> {};
struct elem_spec : pegtl::seq<kw_elem, ws_required, element_symbol> {};
struct index_comp_spec : pegtl::seq<kw_index, ws_required, comp_op, ws, number> {};
struct index_range_spec : pegtl::seq<kw_index, ws_required, range> {};
struct index_exact_spec : pegtl::seq<kw_index, ws_required, number> {};
struct index_spec : pegtl::sor<index_comp_spec, index_range_spec, index_exact_spec> {};

// id/serial: integer exact, range, comparison (same as index)
struct id_comp_spec : pegtl::seq<kw_id, ws_required, comp_op, ws, number> {};
struct id_range_spec : pegtl::seq<kw_id, ws_required, range> {};
struct id_exact_spec : pegtl::seq<kw_id, ws_required, number> {};
struct id_spec : pegtl::sor<id_comp_spec, id_range_spec, id_exact_spec> {};

// alt: single character
struct alt_spec : pegtl::seq<kw_alt, ws_required, alt_id> {};

// b/bfactor: float exact, range, comparison
struct b_comp_spec : pegtl::seq<kw_b, ws_required, comp_op, ws, prop_float> {};
struct b_range_spec : pegtl::seq<kw_b, ws_required, float_range> {};
struct b_exact_spec : pegtl::seq<kw_b, ws_required, prop_float> {};
struct b_spec : pegtl::sor<b_comp_spec, b_range_spec, b_exact_spec> {};

// frag/fragment: integer exact, range, comparison (same as index)
struct frag_comp_spec : pegtl::seq<kw_frag, ws_required, comp_op, ws, number> {};
struct frag_range_spec : pegtl::seq<kw_frag, ws_required, range> {};
struct frag_exact_spec : pegtl::seq<kw_frag, ws_required, number> {};
struct frag_spec : pegtl::sor<frag_comp_spec, frag_range_spec, frag_exact_spec> {};

// Keyword-only specifiers
struct protein_spec : kw_protein {};
struct ligand_spec : kw_ligand {};
struct water_spec : kw_water {};
struct solvent_spec : kw_solvent {};
struct organic_spec : kw_organic {};
struct backbone_spec : kw_backbone {};
struct sidechain_spec : kw_sidechain {};
struct metal_spec : kw_metal {};
struct capping_spec : kw_capping {};

struct heavy_spec : kw_heavy {};
struct polar_hydrogen_spec : kw_polar_hydrogen {};
struct nonpolar_hydrogen_spec : kw_nonpolar_hydrogen {};
struct hydrogen_spec : kw_hydrogen {};

struct helix_spec : kw_helix {};
struct sheet_spec : kw_sheet {};
struct turn_spec : kw_turn {};
struct loop_spec : kw_loop {};

struct all_spec : kw_all {};
struct none_spec : kw_none {};

// Hierarchical macro: //chain/resi/name
struct macro_prefix : pegtl::string<'/', '/'> {};
struct macro_chain : pegtl::opt<chain_id> {};
struct macro_resi : pegtl::opt<number> {};
struct macro_name : pegtl::opt<glob_pattern> {};
struct macro_spec : pegtl::seq<macro_prefix, macro_chain, pegtl::one<'/'>, macro_resi,
                               pegtl::one<'/'>, macro_name> {};

// Forward declarations for recursive grammar
struct expression;
struct primary;

// Parentheses markers for action tracking
struct open_paren : pegtl::one<'('> {};
struct close_paren : pegtl::one<')'> {};

struct paren_expr : pegtl::seq<open_paren, ws, expression, ws, close_paren> {};

// Distance operator suffixes (infix syntax: <selection> around <radius>)
struct around_suffix : pegtl::seq<kw_around, ws_required, float_num> {};
struct expand_suffix : pegtl::seq<kw_expand, ws_required, float_num> {};
struct beyond_suffix : pegtl::seq<kw_beyond, ws_required, float_num> {};
struct distance_suffix : pegtl::sor<expand_suffix, around_suffix, beyond_suffix> {};

// All specifiers (order matters - longer matches first)
struct specifier
    : pegtl::sor<macro_spec, name_spec, resn_spec, resi_spec, chain_spec, elem_spec, index_spec,
                 id_spec, alt_spec, b_spec, frag_spec, protein_spec, ligand_spec, water_spec,
                 solvent_spec, organic_spec, backbone_spec, sidechain_spec, metal_spec,
                 capping_spec, helix_spec, sheet_spec, turn_spec, loop_spec, heavy_spec,
                 polar_hydrogen_spec, nonpolar_hydrogen_spec, hydrogen_spec, all_spec, none_spec> {
};

struct primary : pegtl::sor<paren_expr, specifier> {};

// Distance expression: primary optionally followed by a distance suffix
struct distance_expr : pegtl::seq<primary, pegtl::opt<pegtl::seq<ws_required, distance_suffix>>> {};

// Operator markers for action tracking
struct not_op : kw_not {};
struct and_op : kw_and {};
struct or_op : kw_or {};
struct xor_op : kw_xor {};

// Forward declaration for expansion operators
struct not_expr;

// Expansion operators as prefix on not_expr
struct byres_expr : pegtl::seq<kw_byres, ws_required, not_expr> {};
struct bychain_expr : pegtl::seq<kw_bychain, ws_required, not_expr> {};

// Expression grammar with precedence
struct not_expr : pegtl::sor<pegtl::seq<not_op, ws_required, not_expr>, byres_expr, bychain_expr,
                             distance_expr> {};

struct and_expr
    : pegtl::seq<not_expr, pegtl::star<pegtl::seq<ws_required, and_op, ws_required, not_expr>>> {};

struct or_expr
    : pegtl::seq<and_expr, pegtl::star<pegtl::seq<ws_required, or_op, ws_required, and_expr>>> {};

struct xor_expr
    : pegtl::seq<or_expr, pegtl::star<pegtl::seq<ws_required, xor_op, ws_required, or_expr>>> {};

// Wrapped rather than derived: a rule that derives from xor_expr matches under
// its own type, so PEGTL would never run Action<xor_expr> and the xor operands
// would never be combined.
struct expression : pegtl::seq<xor_expr> {};
struct selection : pegtl::seq<ws, expression, ws, pegtl::eof> {};

} // namespace Grammar

// ============================================================================
// Parser State
// ============================================================================

/// Tracks operator counts at a given nesting level
struct OpContext {
    int and_count = 0;
    int or_count = 0;
    int xor_count = 0;
    int not_count = 0;
};

/// Parser state with operand stack and operator context
struct ParserState {
    std::stack<Predicate::Ptr> operands;
    std::string current_value;
    std::vector<std::string> value_list;

    // Numeric state for resi/index
    int first_number = 0;
    int second_number = 0;
    ResiPredicate::Op comp_op = ResiPredicate::Op::EQ;

    // Float state for b-factor
    float first_float = 0.0f;
    float second_float = 0.0f;

    // Distance predicate state
    float current_radius = 0.0f;

    // Hierarchical macro state
    // An omitted chain is any chain; an empty one, written "", is a blank chain ID.
    std::optional<std::string> macro_chain;
    int macro_resi = -1;
    std::string macro_name;

    // Operator context stack (one per nesting level)
    std::stack<OpContext> contexts;

    ParserState() { contexts.push(OpContext{}); }

    OpContext& CurrentContext() { return contexts.top(); }

    void PushContext() { contexts.push(OpContext{}); }

    void PopContext() {
        if (contexts.size() > 1) {
            contexts.pop();
        }
    }

    void PushOperand(Predicate::Ptr pred) { operands.push(std::move(pred)); }

    Predicate::Ptr PopOperand() {
        if (operands.empty()) {
            throw SelectionError("Internal parser error: operand stack underflow");
        }
        auto pred = std::move(operands.top());
        operands.pop();
        return pred;
    }

    Predicate::Ptr GetResult() {
        if (operands.empty()) {
            throw SelectionError("Internal parser error: no result");
        }
        return operands.top();
    }
};

// ============================================================================
// Internal Predicate Implementations
// ============================================================================

/// Always-true predicate for empty selections and 'all' keyword
class TruePredicateImpl : public Predicate {
public:
    bool Evaluate(Context&, const OEChem::OEAtomBase&) const override { return true; }
    [[nodiscard]] std::string ToCanonical() const override { return "all"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::ALL_MATCH; }
};

/// Always-false predicate for 'none' keyword
class FalsePredicateImpl : public Predicate {
public:
    bool Evaluate(Context&, const OEChem::OEAtomBase&) const override { return false; }
    [[nodiscard]] std::string ToCanonical() const override { return "none"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::NO_MATCH; }
};

int parse_int_token(const std::string& token) {
    try {
        size_t consumed = 0;
        const long long value = std::stoll(token, &consumed);
        if (consumed != token.size() || value < std::numeric_limits<int>::min() ||
            value > std::numeric_limits<int>::max()) {
            throw SelectionError("Invalid integer value: " + token);
        }
        return static_cast<int>(value);
    } catch (const SelectionError&) {
        throw;
    } catch (const std::exception&) {
        throw SelectionError("Invalid integer value: " + token);
    }
}

float parse_float_token(const std::string& token) {
    try {
        size_t consumed = 0;
        const float value = std::stof(token, &consumed);
        if (consumed != token.size() || !std::isfinite(value)) {
            throw SelectionError("Invalid numeric value: " + token);
        }
        return value;
    } catch (const SelectionError&) {
        throw;
    } catch (const std::exception&) {
        throw SelectionError("Invalid numeric value: " + token);
    }
}

// ============================================================================
// Parser Actions
// ============================================================================

template <typename Rule>
struct Action : pegtl::nothing<Rule> {};

std::string without_quotes(const std::string& text) {
    if (text.size() >= 2 && text.front() == '"' && text.back() == '"') {
        return text.substr(1, text.size() - 2);
    }
    return text;
}

// Value capture
template <>
struct Action<Grammar::value> {
    template <typename ActionInput>
    static void apply(const ActionInput& in, ParserState& state) {
        const std::string val = without_quotes(in.string());
        state.current_value = val;
        state.value_list.push_back(val);
    }
};

// Clear value list on keyword
template <>
struct Action<Grammar::kw_name> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.value_list.clear();
    }
};

template <>
struct Action<Grammar::kw_resn> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.value_list.clear();
    }
};

// Name specifier with multi-value support
template <>
struct Action<Grammar::name_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        if (state.value_list.size() == 1) {
            state.PushOperand(std::make_shared<NamePredicate>(state.value_list[0]));
        } else {
            // Multiple values become OR predicate
            std::vector<Predicate::Ptr> children;
            children.reserve(state.value_list.size());
            for (const auto& val : state.value_list) {
                children.push_back(std::make_shared<NamePredicate>(val));
            }
            state.PushOperand(std::make_shared<OrPredicate>(std::move(children)));
        }
        state.value_list.clear();
    }
};

template <>
struct Action<Grammar::resn_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        if (state.value_list.size() == 1) {
            state.PushOperand(std::make_shared<ResnPredicate>(state.value_list[0]));
        } else {
            std::vector<Predicate::Ptr> children;
            children.reserve(state.value_list.size());
            for (const auto& val : state.value_list) {
                children.push_back(std::make_shared<ResnPredicate>(val));
            }
            state.PushOperand(std::make_shared<OrPredicate>(std::move(children)));
        }
        state.value_list.clear();
    }
};

// Number capture
template <>
struct Action<Grammar::number> {
    template <typename ActionInput>
    static void apply(const ActionInput& in, ParserState& state) {
        state.second_number = state.first_number;
        state.first_number = parse_int_token(in.string());
    }
};

// Comparison operators
template <>
struct Action<Grammar::comp_ge> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.comp_op = ResiPredicate::Op::GE;
    }
};

template <>
struct Action<Grammar::comp_le> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.comp_op = ResiPredicate::Op::LE;
    }
};

template <>
struct Action<Grammar::comp_gt> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.comp_op = ResiPredicate::Op::GT;
    }
};

template <>
struct Action<Grammar::comp_lt> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.comp_op = ResiPredicate::Op::LT;
    }
};

// Residue specifiers
template <>
struct Action<Grammar::resi_comp_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<ResiPredicate>(state.first_number, state.comp_op));
        state.comp_op = ResiPredicate::Op::EQ;
    }
};

template <>
struct Action<Grammar::resi_range_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<ResiPredicate>(state.second_number, state.first_number));
    }
};

template <>
struct Action<Grammar::resi_exact_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(
            std::make_shared<ResiPredicate>(state.first_number, ResiPredicate::Op::EQ));
    }
};

// Chain and element
template <>
struct Action<Grammar::chain_id> {
    template <typename ActionInput>
    static void apply(const ActionInput& in, ParserState& state) {
        state.current_value = without_quotes(in.string());
    }
};

template <>
struct Action<Grammar::chain_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<ChainPredicate>(state.current_value));
    }
};

template <>
struct Action<Grammar::element_symbol> {
    template <typename ActionInput>
    static void apply(const ActionInput& in, ParserState& state) {
        state.current_value = in.string();
    }
};

template <>
struct Action<Grammar::elem_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<ElemPredicate>(state.current_value));
    }
};

// Index specifiers
template <>
struct Action<Grammar::index_comp_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        IndexPredicate::Op index_op;
        switch (state.comp_op) {
            case ResiPredicate::Op::LT:
                index_op = IndexPredicate::Op::LT;
                break;
            case ResiPredicate::Op::LE:
                index_op = IndexPredicate::Op::LE;
                break;
            case ResiPredicate::Op::GT:
                index_op = IndexPredicate::Op::GT;
                break;
            case ResiPredicate::Op::GE:
                index_op = IndexPredicate::Op::GE;
                break;
            default:
                index_op = IndexPredicate::Op::EQ;
                break;
        }
        state.PushOperand(std::make_shared<IndexPredicate>(
            static_cast<unsigned int>(state.first_number), index_op));
        state.comp_op = ResiPredicate::Op::EQ;
    }
};

template <>
struct Action<Grammar::index_range_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(
            std::make_shared<IndexPredicate>(static_cast<unsigned int>(state.second_number),
                                             static_cast<unsigned int>(state.first_number)));
    }
};

template <>
struct Action<Grammar::index_exact_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<IndexPredicate>(
            static_cast<unsigned int>(state.first_number), IndexPredicate::Op::EQ));
    }
};

// Id/serial specifiers
template <>
struct Action<Grammar::id_comp_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        IdPredicate::Op id_op;
        switch (state.comp_op) {
            case ResiPredicate::Op::LT:
                id_op = IdPredicate::Op::LT;
                break;
            case ResiPredicate::Op::LE:
                id_op = IdPredicate::Op::LE;
                break;
            case ResiPredicate::Op::GT:
                id_op = IdPredicate::Op::GT;
                break;
            case ResiPredicate::Op::GE:
                id_op = IdPredicate::Op::GE;
                break;
            default:
                id_op = IdPredicate::Op::EQ;
                break;
        }
        state.PushOperand(std::make_shared<IdPredicate>(state.first_number, id_op));
        state.comp_op = ResiPredicate::Op::EQ;
    }
};

template <>
struct Action<Grammar::id_range_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<IdPredicate>(state.second_number, state.first_number));
    }
};

template <>
struct Action<Grammar::id_exact_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<IdPredicate>(state.first_number, IdPredicate::Op::EQ));
    }
};

// Alt specifier
template <>
struct Action<Grammar::alt_id> {
    template <typename ActionInput>
    static void apply(const ActionInput& in, ParserState& state) {
        state.current_value = in.string();
    }
};

template <>
struct Action<Grammar::alt_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<AltPredicate>(state.current_value));
    }
};

// B-factor specifiers
template <>
struct Action<Grammar::b_comp_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        BFactorPredicate::Op b_op;
        switch (state.comp_op) {
            case ResiPredicate::Op::LT:
                b_op = BFactorPredicate::Op::LT;
                break;
            case ResiPredicate::Op::LE:
                b_op = BFactorPredicate::Op::LE;
                break;
            case ResiPredicate::Op::GT:
                b_op = BFactorPredicate::Op::GT;
                break;
            case ResiPredicate::Op::GE:
                b_op = BFactorPredicate::Op::GE;
                break;
            default:
                b_op = BFactorPredicate::Op::EQ;
                break;
        }
        state.PushOperand(std::make_shared<BFactorPredicate>(state.first_float, b_op));
        state.comp_op = ResiPredicate::Op::EQ;
    }
};

template <>
struct Action<Grammar::b_range_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(
            std::make_shared<BFactorPredicate>(state.second_float, state.first_float));
    }
};

template <>
struct Action<Grammar::b_exact_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(
            std::make_shared<BFactorPredicate>(state.first_float, BFactorPredicate::Op::EQ));
    }
};

// Fragment specifiers
template <>
struct Action<Grammar::frag_comp_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        FragmentPredicate::Op frag_op;
        switch (state.comp_op) {
            case ResiPredicate::Op::LT:
                frag_op = FragmentPredicate::Op::LT;
                break;
            case ResiPredicate::Op::LE:
                frag_op = FragmentPredicate::Op::LE;
                break;
            case ResiPredicate::Op::GT:
                frag_op = FragmentPredicate::Op::GT;
                break;
            case ResiPredicate::Op::GE:
                frag_op = FragmentPredicate::Op::GE;
                break;
            default:
                frag_op = FragmentPredicate::Op::EQ;
                break;
        }
        state.PushOperand(std::make_shared<FragmentPredicate>(
            static_cast<unsigned int>(state.first_number), frag_op));
        state.comp_op = ResiPredicate::Op::EQ;
    }
};

template <>
struct Action<Grammar::frag_range_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(
            std::make_shared<FragmentPredicate>(static_cast<unsigned int>(state.second_number),
                                                static_cast<unsigned int>(state.first_number)));
    }
};

template <>
struct Action<Grammar::frag_exact_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<FragmentPredicate>(
            static_cast<unsigned int>(state.first_number), FragmentPredicate::Op::EQ));
    }
};

// Component specifiers
template <>
struct Action<Grammar::protein_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<ProteinPredicate>());
    }
};

template <>
struct Action<Grammar::ligand_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<LigandPredicate>());
    }
};

template <>
struct Action<Grammar::water_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<WaterPredicate>());
    }
};

template <>
struct Action<Grammar::solvent_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<SolventPredicate>());
    }
};

template <>
struct Action<Grammar::organic_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<OrganicPredicate>());
    }
};

template <>
struct Action<Grammar::backbone_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<BackbonePredicate>());
    }
};

template <>
struct Action<Grammar::sidechain_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<SidechainPredicate>());
    }
};

template <>
struct Action<Grammar::metal_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<MetalPredicate>());
    }
};

template <>
struct Action<Grammar::capping_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<CappingPredicate>());
    }
};

// Atom type specifiers
template <>
struct Action<Grammar::heavy_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<HeavyPredicate>());
    }
};

template <>
struct Action<Grammar::hydrogen_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<HydrogenPredicate>());
    }
};

template <>
struct Action<Grammar::polar_hydrogen_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<PolarHydrogenPredicate>());
    }
};

template <>
struct Action<Grammar::nonpolar_hydrogen_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<NonpolarHydrogenPredicate>());
    }
};

// Secondary structure specifiers
template <>
struct Action<Grammar::helix_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<HelixPredicate>());
    }
};

template <>
struct Action<Grammar::sheet_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<SheetPredicate>());
    }
};

template <>
struct Action<Grammar::turn_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<TurnPredicate>());
    }
};

template <>
struct Action<Grammar::loop_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<LoopPredicate>());
    }
};

// Special specifiers
template <>
struct Action<Grammar::all_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<TruePredicateImpl>());
    }
};

template <>
struct Action<Grammar::none_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushOperand(std::make_shared<FalsePredicateImpl>());
    }
};

// Hierarchical macro actions
template <>
struct Action<Grammar::macro_prefix> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.macro_chain.reset();
        state.macro_resi = -1;
        state.macro_name.clear();
    }
};

template <>
struct Action<Grammar::macro_chain> {
    template <typename ActionInput>
    static void apply(const ActionInput& in, ParserState& state) {
        if (!in.empty()) {
            state.macro_chain = without_quotes(in.string());
        }
    }
};

template <>
struct Action<Grammar::macro_resi> {
    template <typename ActionInput>
    static void apply(const ActionInput& in, ParserState& state) {
        if (std::string s = in.string(); !s.empty()) {
            state.macro_resi = parse_int_token(s);
        }
    }
};

template <>
struct Action<Grammar::macro_name> {
    template <typename ActionInput>
    static void apply(const ActionInput& in, ParserState& state) {
        state.macro_name = in.string();
    }
};

template <>
struct Action<Grammar::macro_spec> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        std::vector<Predicate::Ptr> conditions;

        if (state.macro_chain) {
            conditions.push_back(std::make_shared<ChainPredicate>(*state.macro_chain));
        }
        if (state.macro_resi >= 0) {
            conditions.push_back(
                std::make_shared<ResiPredicate>(state.macro_resi, ResiPredicate::Op::EQ));
        }
        if (!state.macro_name.empty()) {
            conditions.push_back(std::make_shared<NamePredicate>(state.macro_name));
        }

        if (conditions.empty()) {
            state.PushOperand(std::make_shared<TruePredicateImpl>());
        } else if (conditions.size() == 1) {
            state.PushOperand(std::move(conditions[0]));
        } else {
            state.PushOperand(std::make_shared<AndPredicate>(std::move(conditions)));
        }
    }
};

// Float capture for property predicates (b-factor)
template <>
struct Action<Grammar::prop_float> {
    template <typename ActionInput>
    static void apply(const ActionInput& in, ParserState& state) {
        state.second_float = state.first_float;
        state.first_float = parse_float_token(in.string());
    }
};

// Float capture for distance predicates
template <>
struct Action<Grammar::float_num> {
    template <typename ActionInput>
    static void apply(const ActionInput& in, ParserState& state) {
        state.current_radius = parse_float_token(in.string());
    }
};

// Distance operator suffixes (infix: selection first, then operator + radius)
template <>
struct Action<Grammar::around_suffix> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        auto reference = state.PopOperand();
        state.PushOperand(
            std::make_shared<AroundPredicate>(state.current_radius, std::move(reference)));
    }
};

template <>
struct Action<Grammar::expand_suffix> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        auto reference = state.PopOperand();
        state.PushOperand(
            std::make_shared<ExpandPredicate>(state.current_radius, std::move(reference)));
    }
};

template <>
struct Action<Grammar::beyond_suffix> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        auto reference = state.PopOperand();
        state.PushOperand(
            std::make_shared<BeyondPredicate>(state.current_radius, std::move(reference)));
    }
};

// Expansion operators (prefix on not_expr)
template <>
struct Action<Grammar::byres_expr> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        auto child = state.PopOperand();
        state.PushOperand(std::make_shared<ByResPredicate>(std::move(child)));
    }
};

template <>
struct Action<Grammar::bychain_expr> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        auto child = state.PopOperand();
        state.PushOperand(std::make_shared<ByChainPredicate>(std::move(child)));
    }
};

// Parentheses - context management
template <>
struct Action<Grammar::open_paren> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PushContext();
    }
};

template <>
struct Action<Grammar::close_paren> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.PopContext();
    }
};

// Operator tracking
template <>
struct Action<Grammar::not_op> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.CurrentContext().not_count++;
    }
};

template <>
struct Action<Grammar::and_op> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.CurrentContext().and_count++;
    }
};

template <>
struct Action<Grammar::or_op> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.CurrentContext().or_count++;
    }
};

template <>
struct Action<Grammar::xor_op> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        state.CurrentContext().xor_count++;
    }
};

// Apply NOT
template <>
struct Action<Grammar::not_expr> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        if (auto& ctx = state.CurrentContext(); ctx.not_count > 0) {
            const int not_count = ctx.not_count;
            ctx.not_count = 0;

            if (!state.operands.empty()) {
                for (int i = 0; i < not_count; ++i) {
                    auto operand = state.PopOperand();
                    state.PushOperand(std::make_shared<NotPredicate>(std::move(operand)));
                }
            }
        }
    }
};

// Apply AND
template <>
struct Action<Grammar::and_expr> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        if (auto& ctx = state.CurrentContext(); ctx.and_count > 0) {
            const int and_count = ctx.and_count;
            ctx.and_count = 0;

            if (state.operands.size() >= static_cast<size_t>(and_count) + 1) {
                std::vector<Predicate::Ptr> children;
                for (int i = 0; i <= and_count; ++i) {
                    children.push_back(state.PopOperand());
                }
                std::reverse(children.begin(), children.end());
                state.PushOperand(std::make_shared<AndPredicate>(std::move(children)));
            }
        }
    }
};

// Apply OR
template <>
struct Action<Grammar::or_expr> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        if (auto& ctx = state.CurrentContext(); ctx.or_count > 0) {
            const int or_count = ctx.or_count;
            ctx.or_count = 0;

            if (state.operands.size() >= static_cast<size_t>(or_count) + 1) {
                std::vector<Predicate::Ptr> children;
                for (int i = 0; i <= or_count; ++i) {
                    children.push_back(state.PopOperand());
                }
                std::reverse(children.begin(), children.end());
                state.PushOperand(std::make_shared<OrPredicate>(std::move(children)));
            }
        }
    }
};

// Apply XOR
template <>
struct Action<Grammar::xor_expr> {
    template <typename ActionInput>
    static void apply(const ActionInput&, ParserState& state) {
        if (auto& ctx = state.CurrentContext(); ctx.xor_count > 0) {
            const int xor_count = ctx.xor_count;
            ctx.xor_count = 0;

            if (state.operands.size() >= static_cast<size_t>(xor_count) + 1) {
                std::vector<Predicate::Ptr> children;
                for (int i = 0; i <= xor_count; ++i) {
                    children.push_back(state.PopOperand());
                }
                std::reverse(children.begin(), children.end());
                state.PushOperand(std::make_shared<XOrPredicate>(std::move(children)));
            }
        }
    }
};

// ============================================================================
// Public API
// ============================================================================

Predicate::Ptr parse_selection(const std::string& sele) {
    if (sele.empty()) {
        return std::make_shared<TruePredicateImpl>();
    }

    ParserState state;
    pegtl::memory_input input(sele, "selection");

    try {
        if (!pegtl::parse<Grammar::selection, Action>(input, state)) {
            throw SelectionError("Failed to parse selection: " + sele);
        }
    } catch (const pegtl::parse_error& e) {
        throw SelectionError(e.what());
    }

    if (state.operands.empty()) {
        throw SelectionError("No predicate created for: " + sele);
    }

    return state.GetResult();
}

} // namespace vallis::chem::select::detail
