#include "chain_names.h"

#include <algorithm>
#include <cctype>
#include <initializer_list>
#include <stdexcept>
#include <string_view>

namespace vallis::chem::detail {

namespace {

/// The texts in one string.
std::string joined(std::initializer_list<std::string_view> texts) {
    std::string out;
    for (const std::string_view text : texts) out += text;
    return out;
}

/// \p name with each control character written as \\xNN, since what() ends at a NUL.
std::string printable(const std::string& name) {
    static constexpr std::string_view DIGITS = "0123456789abcdef";
    std::string out;
    for (const char c : name) {
        const auto code = static_cast<unsigned char>(c);
        if (std::iscntrl(code) != 0) {
            out += "\\x";
            out += DIGITS[code / 16];
            out += DIGITS[code % 16];
        } else {
            out += c;
        }
    }
    return out;
}

/// True for a name that a list, a selection or a file could not hold as one word.
bool is_refused(const std::string& name) {
    return std::any_of(name.begin(), name.end(), [](unsigned char c) {
        // A semicolon ends a token of COMPND, which lists the chains. OEChem takes a chain id
        // as a C string, so a NUL would cut it short and could merge two renamed chains.
        return c == ',' || c == ':' || c == ';' || c == '\'' || c == '"' || std::isspace(c) != 0 ||
               std::iscntrl(c) != 0;
    });
}

} // namespace

std::map<std::string, std::string> changed_chain_names(
    const std::map<std::string, std::string>& names, const std::set<std::string>& known,
    const std::string& function) {
    std::map<std::string, std::string> changed;
    std::map<std::string, std::string> taken; // the old id by the new one
    for (const std::string& chain : known) {
        if (names.count(chain) == 0) taken.emplace(chain, chain);
    }
    for (const auto& [from, to] : names) {
        if (from != to) {
            if (to.empty()) {
                throw std::invalid_argument(
                    joined({function, ": the new name of chain '", from, "' is empty"}));
            }
            if (is_refused(to)) {
                throw std::invalid_argument(
                    joined({function, ": the new name '", printable(to), "' of chain '", from,
                            "' has a comma, a colon, a semicolon, a quotation mark, white space",
                            " or a control character"}));
            }
            changed.emplace(from, to);
        }
        const auto [other, added] = taken.emplace(to, from);
        if (!added) {
            throw std::invalid_argument(joined({function, ": chains '", other->second, "' and '",
                                                from, "' would both be '", to, "'"}));
        }
    }
    return changed;
}

void check_chain_is_known(const std::string& chain, const std::set<std::string>& known,
                          const std::string& function) {
    if (known.count(chain) != 0) return;
    std::string message = joined({function, ": there is no chain '", printable(chain), "'"});
    std::string_view separator = "; the chains are ";
    for (const std::string& other : known) {
        message += joined({separator, "'", other, "'"});
        separator = ", ";
    }
    throw std::invalid_argument(message);
}

} // namespace vallis::chem::detail
