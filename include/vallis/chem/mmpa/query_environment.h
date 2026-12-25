#ifndef VALLIS_MMPA_QUERY_ENVIRONMENT_H
#define VALLIS_MMPA_QUERY_ENVIRONMENT_H

#include <string>
#include <vector>

namespace vallis::chem::desalt {
class Desalter;
} // namespace vallis::chem::desalt

namespace vallis::chem::mmpa {

/// \brief Local environment observed while fragmenting a query molecule.
class QueryEnvironment {
public:
    QueryEnvironment() = default;
    QueryEnvironment(std::string constant_smiles, std::string variable_smiles,
                     unsigned int cut_count, unsigned int radius, std::string smarts,
                     std::string pseudo_smiles, std::string parent_smarts);

    const std::string& GetConstantSmiles() const;
    const std::string& GetVariableSmiles() const;
    unsigned int GetCutCount() const;
    unsigned int GetRadius() const;
    const std::string& GetSmarts() const;
    const std::string& GetPseudoSmiles() const;
    const std::string& GetParentSmarts() const;

private:
    std::string constant_smiles_;
    std::string variable_smiles_;
    unsigned int cut_count_ = 0;
    unsigned int radius_ = 0;
    std::string smarts_;
    std::string pseudo_smiles_;
    std::string parent_smarts_;
};

std::vector<QueryEnvironment> compute_query_environments(
    const std::string& smiles, unsigned int min_radius = 0, unsigned int max_radius = 5,
    const desalt::Desalter* desalter = nullptr);

bool smiles_contains_substructure(const std::string& smiles, const std::string& smarts);

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_QUERY_ENVIRONMENT_H
