##################################################
# Label formatting
##################################################

# Full chemical name
chem.name = function(chemical = "") {
    if (chemical == "") {
        return("")
    }

    full.name = switch(
        chemical,
        PFOA = "Perfluorooctanoic acid",
        PFOS = "Perfluorooctanesulfonic acid",
        PFHpS = "Perfluoroheptanesulfonic acid"
    )

    return(sprintf("%s (%s)", full.name, chemical))
}

variable.desc = function(chemical = "", variable = "") {
    if ((chemical == "") | (variable == "")) {
        return("")
    }

    vsplit = strsplit(variable, "_")[[1]]

    # variable
    metric = switch(
        vsplit[1],
        conc = "Concentration",
        time = "Exposure Duration",
        conc.time = "Concentration & Duration",
    )

    # variable levels
    levels = switch(
        vsplit[1],
        time = c(24, 48, 72),
        conc = switch(
            chemical,
            PFOA = c(0, 100, 250, 400),
            PFOS = c(0, 300, 400, 500),
            PFHpS = c(0, 400, 550, 700)
        )
    )

    # variable level units
    units = switch(
        vsplit[1],
        time = "hr",
        conc = "uM"
    )

    # Interaction
    if (variable == "conc.time") {
        return(metric)
    }
    
    # Continuous
    if (length(vsplit) == 1) {
        levels.list = paste(paste(levels, units, sep = " "), collapse = ", ")
        return(sprintf("%s: %s", metric, levels.list))
    }
    
    # Discrete factors
    if (length(vsplit) == 4) {
        return(sprintf("%s: %s %s vs. %s %s", metric, vsplit[4], units, vsplit[2], units))
    }

    return("")
}
