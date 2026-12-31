/*
 * SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
 *
 * SPDX-License-Identifier: GPL-3.0-only
 */

#include <cctype>
#include <charconv>
#include <fstream>
#include <iomanip>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include <Rcpp.h>

#include "simdjson.h"
#include "simdjson.cpp"

#include "utils.h"
#include "splash/splash.cpp"

namespace {

struct MSLibSpectrum
{
    std::vector<double> mzs, intensities;
    std::vector<std::string> annotations;
};

struct MSLibRecord
{
    std::unordered_map<std::string, std::string> values;
    MSLibSpectrum spectrum;
};

bool calculateSPLASHIfMissing(MSLibRecord &record)
{
    const auto splashIt = record.values.find("SPLASH");
    if (splashIt != record.values.end() && !splashIt->second.empty() && splashIt->second != "NA" &&
        splashIt->second != "n/a" && splashIt->second != "N/A")
        return false;

    const auto &mzs = record.spectrum.mzs;
    const auto &intensities = record.spectrum.intensities;
    if (mzs.empty() || mzs.size() != intensities.size())
        return false;

    const double maxIntensity = *std::max_element(intensities.begin(), intensities.end());
    if (maxIntensity <= 0)
        return false;

    std::vector<std::pair<double, double>> spectrum;
    spectrum.reserve(mzs.size());
    for (size_t i = 0; i < mzs.size(); ++i)
        spectrum.emplace_back(mzs[i], intensities[i] / maxIntensity * 100.0);

    record.values["SPLASH"] = splash_cpp::splashIt(spectrum, '1');
    return true;
}

bool parseMSPComments(const std::string &comments, const std::string &field, std::string &out)
{
    const std::string toMatch = '"' + field + '=';
    auto start = comments.find(toMatch);
    if (start != std::string::npos)
    {
        start += toMatch.length();
        const auto end = comments.find('"', start);
        if (end != std::string::npos)
        {
            out = comments.substr(start, end-start);
            return true;
        }
    }
    return false;
}

void fixAnnFormula(std::string &form)
{
    trim(form);
    
    // get rid of trailing charges
    const auto len = form.length();
    if (len > 0 && (form[len-1] == '+' || form[len-1] == '-'))
        form.pop_back();
    if (hasWS(form))
        form.clear(); // formulas with whitespace are invalid and cleared out
}

bool getJSONField(const simdjson::dom::element &object, const char *name, simdjson::dom::element &value)
{
    return object.at_key(name).get(value) == simdjson::SUCCESS;
}

bool getJSONStringField(const simdjson::dom::element &object, const char *name, std::string &value)
{
    simdjson::dom::element field;
    if (!getJSONField(object, name, field))
        return false;

    auto jsonString = field.get_string();
    if (jsonString.error() != simdjson::SUCCESS)
        return false;

    const auto &str = jsonString.value();
    value.assign(str.data(), str.size());
    return true;
}

bool getJSONScalarStringField(const simdjson::dom::element &object, const char *name, std::string &value)
{
    simdjson::dom::element field;
    if (!getJSONField(object, name, field))
        return false;

    auto jsonString = field.get_string();
    if (jsonString.error() == simdjson::SUCCESS)
    {
        const auto &str = jsonString.value();
        value.assign(str.data(), str.size());
        return true;
    }

    if (field.is_int64())
    {
        int64_t number;
        if (field.get_int64().get(number) != simdjson::SUCCESS)
            return false;
        value = std::to_string(number);
        return true;
    }
    if (field.is_uint64())
    {
        uint64_t number;
        if (field.get_uint64().get(number) != simdjson::SUCCESS)
            return false;
        value = std::to_string(number);
        return true;
    }
    if (field.is_double())
    {
        double number;
        if (field.get_double().get(number) != simdjson::SUCCESS)
            return false;

        char buffer[64];
        const auto result = std::to_chars(buffer, buffer + sizeof(buffer), number);
        if (result.ec != std::errc())
            return false;

        value.assign(buffer, result.ptr);
        if (value.find_first_of(".eE") == std::string::npos)
            value += ".0";
        return true;
    }
    return false;
}

bool getJSONArrayField(const simdjson::dom::element &object, const char *name, simdjson::dom::array &value)
{
    simdjson::dom::element field;
    return getJSONField(object, name, field) && field.get_array().get(value) == simdjson::SUCCESS;
}

Rcpp::List convertRecordsToRData(const std::vector<MSLibRecord> &records, const std::vector<std::string> &keys)
{
    if (records.empty())
        return Rcpp::List::create(Rcpp::Named("records") = Rcpp::DataFrame(),
                                  Rcpp::Named("spectraMZs") = Rcpp::List(),
                                  Rcpp::Named("spectraInts") = Rcpp::List(),
                                  Rcpp::Named("annotations") = Rcpp::List());
    
    Rcpp::List recordsList(keys.size());
    recordsList.names() = Rcpp::wrap(std::vector<std::string>(keys.begin(), keys.end()));
    for (const std::string &k : keys)
    {
        std::vector<std::string> vals;
        for (const auto &r : records)
        {
            const auto it = r.values.find(k);
            vals.push_back((it == r.values.end()) ? "NA" : it->second);
        }
        recordsList[k] = vals;
    }
    
    Rcpp::List specListMZs(records.size()), specListInts(records.size()), annList(records.size());
    specListMZs.names() = specListInts.names() = annList.names() = recordsList["DB_ID"];
    for (auto i=0; i<records.size(); ++i)
    {
        specListMZs[i] = records[i].spectrum.mzs;
        specListInts[i] = records[i].spectrum.intensities;
        annList[i] = records[i].spectrum.annotations;
    }
    
    return Rcpp::List::create(Rcpp::Named("records") = Rcpp::DataFrame(recordsList),
                              Rcpp::Named("spectraMZs") = specListMZs,
                              Rcpp::Named("spectraInts") = specListInts,
                              Rcpp::Named("annotations") = annList);
}

}


// [[Rcpp::export]]
int readMSP(Rcpp::CharacterVector file, Rcpp::LogicalVector pc, int chunkSize, bool calcSPLASH,
           Rcpp::Function callback)
{
    const bool pComments = Rcpp::as<bool>(pc);
    std::ifstream fs;
    std::vector<MSLibRecord> records;
    std::vector<std::string> keys;
    std::unordered_set<std::string> keySet;
    size_t totalRead = 0;
    
    const auto flushChunk = [&records, &keys, &callback, &totalRead]()
    {
        if (records.empty())
            return;
        totalRead += records.size();
        callback(convertRecordsToRData(records, keys));
        records.clear();
    };
    
    const auto addKey = [&keys, &keySet](const std::string &k)
    {
        if (keySet.insert(k).second)
            keys.push_back(k);
    };
    const auto parseComment = [&](const std::string &comment, const std::string &outVar, MSLibRecord &record,
                                  const std::string &var, const std::string &altVar = "")
    {
        std::string cv;
        if (record.values.find(outVar) == record.values.end() &&
            (parseMSPComments(comment, var, cv) || (!altVar.empty() && parseMSPComments(comment, altVar, cv))))
        {
            addKey(outVar);
            record.values[outVar] = cv;
        }
    };
    
    fs.open(Rcpp::as<const char *>(file));
    if (fs.is_open())
    {
        std::string line;
        MSLibRecord curRec;
        
        while (std::getline(fs, line))
        {
            auto cPos = line.find(":");
            if (cPos != std::string::npos)
            {
                std::string key = line.substr(0, cPos);
                std::string val = line.substr(cPos + 1);
                trim(key); trim(val);
                
                auto keyLower = key;
                std::transform(keyLower.begin(), keyLower.end(), keyLower.begin(), ::tolower);
                
                if (keyLower == "num peaks")
                {
                    bool getMZ = true;
                    const char *separators = " \t,;:()[]{}"; // separators from NIST manual
                    int numPeaks = std::stoi(val);
                    while (numPeaks && std::getline(fs, line))
                    {
                        const auto lineLen = line.length();
                        std::string::size_type startPos = 0, endPos = 0;
                        do
                        {
                            endPos = line.find_first_of(separators, startPos);
                            const std::string s = line.substr(startPos, endPos - startPos);
                            startPos = endPos + 1;
                            
                            if (s[0] == '"')
                                break; // annotation string --> not supported yet, they seem to be at the end of the line so just skip everything

                            const double val = stod(s);
                            if (getMZ)
                                curRec.spectrum.mzs.push_back(val);
                            else
                            {
                                curRec.spectrum.intensities.push_back(val);
                                --numPeaks;
                            }
                            getMZ = !getMZ;
                        } while (endPos != std::string::npos && (startPos + 1) <= lineLen);
                        // UNDONE: sort peaks?
                    }

                    // NOTE: Num Peaks is always the last entry, finish up record
                    
                    // Parse comments?
                    if (pComments && curRec.values.find("Comments") != curRec.values.end())
                    {
                        const std::string &com = curRec.values["Comments"];
                        parseComment(com, "SMILES", curRec, "SMILES", "computed SMILES");
                        parseComment(com, "InChI", curRec, "InChI", "computed InChI");
                        // NOTE: MoNA saves Splash as uppercase in comments
                        parseComment(com, "SPLASH", curRec, "SPLASH", "Splash");
                        parseComment(com, "CAS", curRec, "cas");
                        parseComment(com, "PubChemCID", curRec, "pubchem cid");
                        parseComment(com, "ChemSpiderID", curRec, "chemspider");
                        parseComment(com, "Ionization", curRec, "ionization");
                        parseComment(com, "Resolution", curRec, "resolution");
                    }
                    
                    if (calcSPLASH && calculateSPLASHIfMissing(curRec))
                        addKey("SPLASH");

                    // ensure there is a DB_ID
                    if (curRec.values.count("DB_ID") == 0)
                    {
                        addKey("DB_ID");
                        curRec.values.insert({std::string("DB_ID"), std::string("ID") + std::to_string(totalRead + records.size() + 1)});
                    }
                    
                    records.push_back(std::move(curRec));
                    curRec = MSLibRecord();
                    
                    if (chunkSize > 0 && static_cast<int>(records.size()) >= chunkSize)
                        flushChunk();
                }
                else
                {
                    if (key == "DB#")
                        key = "DB_ID"; // rename for R name compat
                    else if (key == "Synon" && val == "$:00in-source")
                        continue; // Skip these weird markers
                    
                    addKey(key);
                    
                    auto p = curRec.values.insert({key, val});
                    if (!p.second) // NOT inserted, i.e. already present?
                        curRec.values[key] = p.first->second + ";" + val;
                }
            }
        }
        fs.close();
        flushChunk();
    }
    
    return static_cast<int>(totalRead);
}

// [[Rcpp::export]]
void writeMSPLibrary(Rcpp::CharacterMatrix recordsM, Rcpp::List spectraList, Rcpp::CharacterVector outCV)
{
    // UNDONE: numeric precision seems to reduce
    const char *out = Rcpp::as<const char *>(outCV);
    std::ofstream outf(out);
    outf << std::fixed << std::setprecision(6);
    const Rcpp::CharacterVector fields = Rcpp::colnames(recordsM);
    if (outf.is_open())
    {
        for (int row=0; row<recordsM.nrow(); ++row)
        {
            for (int col=0; col<recordsM.ncol(); ++col)
            {
                const char *f = fields[col], *v = recordsM(row, col);
                outf << ((!strcmp(f, "DB_ID")) ? "DB#" : f) << ": " << v << "\n";
            }
            const Rcpp::DataFrame spec = Rcpp::as<Rcpp::DataFrame>(spectraList[row]);
            outf << "Num Peaks: " << spec.nrow() << "\n";
            const std::vector<double> mzs = spec[0], ints = spec[1];
            for (int srow=0; srow<spec.nrow(); ++srow)
                outf << mzs[srow] << " " << ints[srow] << "\n";
            outf << "\n";
            
            if (row > 0 && (row == (recordsM.nrow()-1) || (row % 25000) == 0))
                Rcpp::Rcout << "Wrote " << row + 1 << " records\n";
        }
        outf.close();
    }
}

// [[Rcpp::export]]
int readMoNAJSON(Rcpp::CharacterVector file, int chunkSize, bool calcSPLASH, Rcpp::Function callback)
{
    const std::unordered_map<std::string, std::string> JSONCompMDMapping =  {
        { "molecular formula", "Formula" },
        { "SMILES", "SMILES" },
        { "InChI", "InChI" },
        { "InChIKey", "InChIKey" },
        { "cas", "CAS" },
        { "pubchem cid", "PubChemCID" },
        { "chemspider", "ChemSpiderID" },
        { "total exact mass", "ExactMass" }
    };
    const std::unordered_map<std::string, std::string> JSONRecMDMapping =  {
        { "instrument", "Instrument" },
        { "instrument type", "Instrument_type" },
        { "ms level", "Spectrum_type" },
        { "ionization", "Ionization" },
        { "Fragmentation", "Fragmentation" },
        { "collision energy", "Collision_energy" },
        { "resolution", "Resolution" },
        { "ionization mode", "Ion_mode" },
        { "precursor m/z", "PrecursorMZ" },
        { "precursor type", "Precursor_type" }
    };
    
    std::ifstream fs;
    simdjson::dom::parser parser;
    std::vector<MSLibRecord> records;
    std::vector<std::string> keys;
    std::unordered_set<std::string> keySet;
    size_t totalRead = 0;
    
    const auto flushChunk = [&records, &keys, &callback, &totalRead]()
    {
        if (records.empty())
            return;
        totalRead += records.size();
        callback(convertRecordsToRData(records, keys));
        records.clear();
    };
    
    const auto addKey = [&keys, &keySet](const std::string &k)
    {
        if (keySet.insert(k).second)
            keys.push_back(k);
    };
    
    const auto getString = [&](const simdjson::dom::element &val, const char *var, MSLibRecord &record,
                               const char *outVar = NULL)
    {
        std::string value;
        if (getJSONScalarStringField(val, var, value))
        {
            if (outVar == NULL)
                outVar = var;
            record.values[outVar] = value;
            addKey(outVar);
            return true;
        }
        return false;
    };
    const auto getStringMD = [&](const simdjson::dom::element &val, MSLibRecord &record,
                                 const std::unordered_map<std::string, std::string> &mapping)
    {
        std::string name;
        if (getJSONStringField(val, "name", name))
        {
            const auto mappedVal = mapping.find(name);
            if (mappedVal != mapping.end())
            {
                std::string value;
                if (getJSONScalarStringField(val, "value", value))
                {
                    // use insert: some values like SMILES etc may be specified double. The MSP files seem to contain
                    // the first value, so stick to that for consistency.
                    const auto p = record.values.insert({mappedVal->second, value});
                    if (p.second) // TRUE if inserted
                        addKey(mappedVal->second);
                }
            }
            return true;
        }
        return false;
    };
    
        
    fs.open(Rcpp::as<const char *>(file));
    if (fs.is_open())
    {
        std::string line;
        while (std::getline(fs, line))
        {
            if (line.empty() || line[0] == '[')
                continue;
            if (line[0] == ']')
                break;
            const auto len = line.length();
            if (line[len-1] == ',')
                line.pop_back();
            simdjson::dom::element d;
            const auto parseError = parser.parse(line).get(d);
            if (parseError != simdjson::SUCCESS)
            {
                Rcpp::stop("JSON parse error: %s", simdjson::error_message(parseError));
            }
            
            MSLibRecord curRec;

            // UNDONE: something better than 'continue'? or throw error in getString?
            
            if (!getString(d, "id", curRec, "DB_ID")) continue;
            
            simdjson::dom::array compounds;
            if (getJSONArrayField(d, "compound", compounds) && compounds.begin() != compounds.end())
            {
                const simdjson::dom::element compound = *compounds.begin();

                // NOTE: these will also be taken from the metaData if present
                getString(compound, "inchi", curRec, "InChI");
                getString(compound, "inchiKey", curRec, "InChIKey");
                
                simdjson::dom::array compoundMetadata;
                if (getJSONArrayField(compound, "metaData", compoundMetadata))
                {
                    for (const auto item : compoundMetadata)
                        getStringMD(item, curRec, JSONCompMDMapping);
                }
                
                simdjson::dom::array names;
                if (getJSONArrayField(compound, "names", names))
                {
                    for (const auto item : names)
                    {
                        std::string name;
                        if (getJSONStringField(item, "name", name))
                        {
                            auto p = curRec.values.insert({"Name", name});
                            if (!p.second) // NOT inserted, i.e. already present?
                            {
                                // Try the same for Synon, paste if already present
                                p = curRec.values.insert({"Synon", name});
                                if (!p.second)
                                    curRec.values["Synon"] = p.first->second + ";" + name;
                                else
                                    addKey("Synon");
                            }
                            else
                                addKey("Name");
                        }
                    }
                }
            }
            
            simdjson::dom::array metadata;
            if (getJSONArrayField(d, "metaData", metadata))
            {
                // NOTE: Some metaData might be present in duplicate (e.g. given/calculated SMILES)
                // For now the last value is always kept
                for (const auto item : metadata)
                    getStringMD(item, curRec, JSONRecMDMapping);
            }
            
            simdjson::dom::element score;
            if (getJSONField(d, "score", score))
                getString(score, "score", curRec, "Score");
            
            std::string spectrum;
            if (getJSONStringField(d, "spectrum", spectrum))
            {
                // m/z / intensity pair is separated by colon, pairs are separated by space
                std::stringstream strm(spectrum);
                double mz, inten;
                char colon; // dummy
                while(strm >> mz >> colon >> inten)
                {
                    curRec.spectrum.mzs.push_back(mz);
                    curRec.spectrum.intensities.push_back(inten);
                }
            }

            simdjson::dom::array annotations;
            if (getJSONArrayField(d, "annotations", annotations))
            {
                curRec.spectrum.annotations.resize(curRec.spectrum.mzs.size());
                for (const auto item : annotations)
                {
                    std::string formula, mzValue;
                    if (getJSONStringField(item, "name", formula) &&
                        getJSONScalarStringField(item, "value", mzValue))
                    {
                        const double mz = std::stod(mzValue);
                        for (size_t i=0; i<curRec.spectrum.mzs.size(); ++i)
                        {
                            if (compareTol(mz, curRec.spectrum.mzs[i], 1E-6))
                            {
                                fixAnnFormula(formula);
                                curRec.spectrum.annotations[i] = formula;
                                break;
                            }
                        }
                    }
                }
            }
            
            simdjson::dom::element splash;
            std::string splashValue;
            if (getJSONField(d, "splash", splash) && getJSONStringField(splash, "splash", splashValue))
            {
                curRec.values["SPLASH"] = splashValue;
                addKey("SPLASH");
            }

            if (calcSPLASH && calculateSPLASHIfMissing(curRec))
                addKey("SPLASH");

            records.push_back(std::move(curRec));
            
            if (chunkSize > 0 && static_cast<int>(records.size()) >= chunkSize)
                flushChunk();
        }
        
        fs.close();
        flushChunk();
    }
    
    return static_cast<int>(totalRead);
}
