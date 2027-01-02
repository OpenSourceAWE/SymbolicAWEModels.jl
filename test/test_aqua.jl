# SPDX-FileCopyrightText: 2024 Uwe Fechner
# SPDX-License-Identifier: MIT

using Aqua, KiteGeometry, SymbolicAWEModels

Aqua.test_all(SymbolicAWEModels; persistent_tasks=false)
