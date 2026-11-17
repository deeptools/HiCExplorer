// The page of hicPlotSV: report.html. One file with inline style and script, no network access.
#ifndef HICX_PLOTSV_REPORT_HPP
#define HICX_PLOTSV_REPORT_HPP

#include <string>

namespace hicx_report {

inline std::string html_head(const std::string& title) { return "<html><title>" + title + "</title><script id=\"hicplotsv-data\" type=\"application/json\">"; }
inline std::string html_tail() { return "</script></html>\n"; }

}  // namespace hicx_report

#endif
