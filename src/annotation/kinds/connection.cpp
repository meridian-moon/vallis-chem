#include "vallis/chem/annotation/kinds.h"

#include "kind_support.h"

#include <limits>
#include <stdexcept>

namespace vallis::chem::annotation {

static_assert(sizeof(ConnectionAnnotation) == sizeof(Annotation));

namespace {
using detail::describe;

bool is_connection_end(const Target& target) {
    return target.form == TargetForm::ATOM ||
           (target.form == TargetForm::REFERENCE_RANGE && target.begin == target.end);
}

Target position(const std::string& reference_id, int number, std::string atom_name) {
    Target target = Target::ReferenceRange(reference_id, number, number);
    target.atom_name = std::move(atom_name);
    return target;
}
} // namespace

double ConnectionAnnotation::GetDistance() const {
    if (!HasProperty("distance")) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    // Validate accepts an INTEGER here (JSON writes 2, not 2.0), so read it as a real.
    const Value& distance = GetProperty("distance");
    return distance.Kind() == ValueKind::INTEGER ? static_cast<double>(distance.AsInt())
                                                 : distance.AsReal();
}

void ConnectionAnnotation::SetDistance(double distance) {
    SetProperty("distance", Value::FromReal(distance));
}

ConnectionAnnotation ConnectionAnnotation::Between(std::string connection_type, const AtomKey& a,
                                                   const AtomKey& b) {
    ConnectionAnnotation connection;
    connection.SetConnectionType(std::move(connection_type));
    connection.AddTarget(Target::Atom(a));
    connection.AddTarget(Target::Atom(b));
    connection.Validate();
    return connection;
}

ConnectionAnnotation ConnectionAnnotation::BetweenPositions(std::string connection_type,
                                                            const std::string& reference_id,
                                                            int position_a, std::string atom_a,
                                                            int position_b, std::string atom_b) {
    ConnectionAnnotation connection;
    connection.SetConnectionType(std::move(connection_type));
    connection.AddTarget(position(reference_id, position_a, std::move(atom_a)));
    connection.AddTarget(position(reference_id, position_b, std::move(atom_b)));
    connection.Validate();
    return connection;
}

ConnectionAnnotation ConnectionAnnotation::FromAnnotation(const Annotation& annotation) {
    detail::require_kind(annotation, KIND_CONNECTION);
    ConnectionAnnotation connection;
    static_cast<Annotation&>(connection) = annotation;
    connection.Validate();
    return connection;
}

void ConnectionAnnotation::Validate() const {
    Annotation::Validate();
    const std::vector<Target> subjects = TargetsWithRole(ROLE_SUBJECT);
    if (subjects.size() != 2) {
        throw std::invalid_argument(describe(*this) +
                                    "a connection needs exactly two SUBJECT targets, found " +
                                    std::to_string(subjects.size()));
    }
    for (const Target& subject : subjects) {
        if (!is_connection_end(subject)) {
            throw std::invalid_argument(describe(*this) +
                                        "a connection's SUBJECT targets must be atoms or "
                                        "reference ranges of one position");
        }
    }
}

} // namespace vallis::chem::annotation
