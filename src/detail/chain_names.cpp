#include "chain_names.h"

#include <algorithm>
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

/// True for a byte of 0x00-0x1f or 0x7f. std::iscntrl would follow the C locale, and a UTF-8 one
/// (which Python sets from the environment) counts some bytes of 0x80 and above on macOS, which
/// are parts of a UTF-8 character.
constexpr bool is_control(unsigned char c) { return c < 0x20 || c == 0x7f; }

/// \p name with each control character written as \\xNN, since what() ends at a NUL.
std::string printable(const std::string& name) {
    static constexpr std::string_view DIGITS = "0123456789abcdef";
    std::string out;
    for (const char c : name) {
        const auto code = static_cast<unsigned char>(c);
        if (is_control(code)) {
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
        // as a C string, so a NUL would cut it short and could merge two renamed chains. The
        // other white space of the C locale, tab to carriage return, consists of control bytes;
        // std::isspace would follow the locale, and a UTF-8 one counts 0xa0 on macOS.
        return c == ',' || c == ':' || c == ';' || c == '\'' || c == '"' || c == ' ' ||
               is_control(c);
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
