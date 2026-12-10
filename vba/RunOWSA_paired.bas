' ==============================================================================
' RunOWSA  (paired-parameter version, Dec 2026)
'
' Replaces the old RunOWSA in Module1. Paste this WHOLE file over the old
' "Sub RunOWSA() ... End Sub" block (the helper EvalOWSA below is new and must
' be pasted too).
'
' What changed vs the old version:
'   Unpaired parameters are varied exactly as before (col K / col L bounds).
'   The 7 IG/UC pairs that RunPSA links (same rows, same ratio/difference
'   rules) are no longer varied one arm at a time. Each pair becomes 2 rows:
'     "(both arms)"         UC moves to its col K / col L bound and IG moves
'                           with it, keeping the base-case ratio (probabilities,
'                           costs) or difference (utilities)  -> level
'     "(IG-UC difference)"  UC stays at base; the IG-UC gap is set to
'                           (1 - OWSA_range) and (1 + OWSA_range) times the
'                           base-case gap                     -> treatment effect
'   17 single rows + 7 x 2 pair rows = 31 scenarios, so the sorted table at
'   row 40 and BuildTornado work unchanged.
' ==============================================================================
Sub RunOWSA()
    Dim t0 As Single: t0 = Timer
    Call InitParamRows

    Dim wsI    As Worksheet: Set wsI = ThisWorkbook.Sheets("Inputs")
    Dim wsIG   As Worksheet: Set wsIG = ThisWorkbook.Sheets("M Trace IG")
    Dim wsUC   As Worksheet: Set wsUC = ThisWorkbook.Sheets("M Trace UC")
    Dim wsO    As Worksheet: Set wsO = ThisWorkbook.Sheets("OWSA")
    Dim wsCtl  As Worksheet: Set wsCtl = ThisWorkbook.Sheets("Control")

    Dim WTP     As Double:  WTP = wsCtl.Cells(10, 5).Value
    Dim nCycles As Integer: nCycles = wsCtl.Cells(5, 8).Value
    Const COHORT As Long = 100000
    Const MAXSC As Integer = 40

    Dim owsaRange As Double
    owsaRange = ThisWorkbook.Names("OWSA_range").RefersToRange.Value

    ' --- Pair definitions: identical to RunPSA ---------------------------------
    ' index:   0 MI prob, 1 Stroke prob, 2 Intervention cost, 3 Background cost,
    '          4 Event-free (No MACE) state utility, 5 Post-MI utility, 6 Post-stroke utility
    Dim pIG As Variant, pUC As Variant, pRatio As Variant, pName As Variant
    pIG = Array(11, 13, 21, 23, 31, 35, 36)
    pUC = Array(12, 14, 22, 24, 32, 37, 38)
    pRatio = Array(True, True, True, True, False, False, False)
    pName = Array("MI probability", "Stroke probability", "Intervention cost", _
                  "Annual background treatment cost", "Event-free state utility", _
                  "Post-MI utility", "Post-stroke utility")
    Dim nPairs As Integer: nPairs = 7

    Application.ScreenUpdating = False
    Application.EnableEvents = False

    wsCtl.Range("ctrl_OWSAOn").Value = True
    wsCtl.Range("ctrl_PSAOn").Value = False

    ' --- Base case: col P = col G for every parameter --------------------------
    Dim j As Integer
    For j = 1 To N_PARAMS
        wsI.Cells(PARAM_ROWS(j), 16).Value = wsI.Cells(PARAM_ROWS(j), 7).Value
    Next j

    Dim baseICER As Double, baseNMB As Double
    Call EvalOWSA(wsIG, wsUC, WTP, COHORT, baseICER, baseNMB)

    ' --- Build the scenario list ------------------------------------------------
    Dim scType(1 To MAXSC) As Integer      ' 0 single row, 1 pair both arms, 2 pair difference
    Dim scRef(1 To MAXSC) As Integer       ' Inputs row (single) or pair index (pair)
    Dim paramName(1 To MAXSC) As String
    Dim includeOWSA(1 To MAXSC) As Boolean
    Dim nSc As Integer: nSc = 0
    Dim p As Integer
    Dim isPairRow As Boolean, incPair As Boolean

    For j = 1 To N_PARAMS
        isPairRow = False
        For p = 0 To nPairs - 1
            If PARAM_ROWS(j) = pIG(p) Or PARAM_ROWS(j) = pUC(p) Then isPairRow = True
        Next p
        If Not isPairRow Then
            nSc = nSc + 1
            scType(nSc) = 0
            scRef(nSc) = PARAM_ROWS(j)
            ' Readable label for the tornado (sheet cells are not changed)
            paramName(nSc) = OWSALabel(CStr(wsI.Cells(PARAM_ROWS(j), 4).Value))
            includeOWSA(nSc) = (UCase(CStr(wsI.Cells(PARAM_ROWS(j), 15).Value)) = "TRUE")
        End If
    Next j

    For p = 0 To nPairs - 1
        incPair = (UCase(CStr(wsI.Cells(pIG(p), 15).Value)) = "TRUE") And _
                  (UCase(CStr(wsI.Cells(pUC(p), 15).Value)) = "TRUE")
        nSc = nSc + 1
        scType(nSc) = 1: scRef(nSc) = p
        paramName(nSc) = pName(p) & " (both arms)"
        includeOWSA(nSc) = incPair
        nSc = nSc + 1
        scType(nSc) = 2: scRef(nSc) = p
        paramName(nSc) = pName(p) & " (IG-UC difference)"
        includeOWSA(nSc) = incPair
    Next p

    ' --- Result arrays ------------------------------------------------------------
    Dim lowerICER(1 To MAXSC) As Double, upperICER(1 To MAXSC) As Double
    Dim lowerNMB(1 To MAXSC)  As Double, upperNMB(1 To MAXSC)  As Double
    Dim icerSwing(1 To MAXSC) As Double, nmbSwing(1 To MAXSC)  As Double

    ' Clear the old raw block (rows 6+) so no old parameter names are left behind
    wsO.Range(wsO.Cells(6, 1), wsO.Cells(5 + N_PARAMS, 14)).ClearContents

    Dim k As Integer, s As Integer, r As Long
    Dim rowP As Long, rIG As Long, rUC As Long
    Dim baseVal As Double, lowerVal As Double, upperVal As Double
    Dim gIG As Double, gUC As Double, ucV As Double, igV As Double
    Dim gapV As Double, scenVal As Double, mult As Double
    Dim icerTmp As Double, nmbTmp As Double

    For k = 1 To nSc
        lowerICER(k) = baseICER: upperICER(k) = baseICER
        lowerNMB(k) = baseNMB:   upperNMB(k) = baseNMB
        icerSwing(k) = 0:        nmbSwing(k) = 0
        If Not includeOWSA(k) Then GoTo NextOWSA

        Application.StatusBar = "OWSA: " & k & "/" & nSc & " - " & paramName(k)

        If scType(k) = 0 Then
            ' ---- Single (unpaired) parameter: unchanged from the old macro ----
            rowP = scRef(k)
            baseVal = wsI.Cells(rowP, 7).Value
            lowerVal = wsI.Cells(rowP, 11).Value
            upperVal = wsI.Cells(rowP, 12).Value

            wsI.Cells(rowP, 16).Value = lowerVal
            Call EvalOWSA(wsIG, wsUC, WTP, COHORT, icerTmp, nmbTmp)
            lowerICER(k) = icerTmp: lowerNMB(k) = nmbTmp

            wsI.Cells(rowP, 16).Value = upperVal
            Call EvalOWSA(wsIG, wsUC, WTP, COHORT, icerTmp, nmbTmp)
            upperICER(k) = icerTmp: upperNMB(k) = nmbTmp

            wsI.Cells(rowP, 16).Value = baseVal
        Else
            ' ---- Paired parameter ----
            p = scRef(k)
            rIG = pIG(p): rUC = pUC(p)
            gIG = wsI.Cells(rIG, 7).Value
            gUC = wsI.Cells(rUC, 7).Value

            If scType(k) = 1 Then
                baseVal = gUC                 ' level: report the UC value
            Else
                baseVal = gIG - gUC           ' effect: report the IG-UC gap
            End If

            For s = 1 To 2                    ' 1 = lower, 2 = upper
                If scType(k) = 1 Then
                    ' Both arms: UC to its bound, IG keeps base ratio / difference
                    If s = 1 Then
                        ucV = wsI.Cells(rUC, 11).Value
                    Else
                        ucV = wsI.Cells(rUC, 12).Value
                    End If
                    If pRatio(p) Then
                        igV = ucV * gIG / gUC
                    Else
                        igV = WorksheetFunction.Min(1, ucV + (gIG - gUC))
                    End If
                    scenVal = ucV
                Else
                    ' Difference: UC at base, gap x (1 -/+ OWSA_range)
                    If s = 1 Then
                        mult = 1 - owsaRange
                    Else
                        mult = 1 + owsaRange
                    End If
                    ucV = gUC
                    gapV = (gIG - gUC) * mult
                    igV = gUC + gapV
                    If Not pRatio(p) Then igV = WorksheetFunction.Min(1, igV)
                    scenVal = gapV
                End If

                wsI.Cells(rUC, 16).Value = ucV
                wsI.Cells(rIG, 16).Value = igV
                Call EvalOWSA(wsIG, wsUC, WTP, COHORT, icerTmp, nmbTmp)

                If s = 1 Then
                    lowerICER(k) = icerTmp: lowerNMB(k) = nmbTmp: lowerVal = scenVal
                Else
                    upperICER(k) = icerTmp: upperNMB(k) = nmbTmp: upperVal = scenVal
                End If
            Next s

            ' Restore both rows of the pair
            wsI.Cells(rUC, 16).Value = gUC
            wsI.Cells(rIG, 16).Value = gIG
        End If

        ' Swings
        icerSwing(k) = Abs(upperICER(k) - lowerICER(k))
        nmbSwing(k) = Abs(upperNMB(k) - lowerNMB(k))

        ' Write RAW data block (rows 6+), same columns as before
        r = 5 + k
        wsO.Cells(r, 1).Value = paramName(k)
        wsO.Cells(r, 3).Value = baseVal
        wsO.Cells(r, 4).Value = lowerVal
        wsO.Cells(r, 5).Value = lowerICER(k)
        wsO.Cells(r, 6).Value = upperVal
        wsO.Cells(r, 7).Value = upperICER(k)
        wsO.Cells(r, 8).Value = baseICER
        wsO.Cells(r, 9).Value = lowerICER(k)
        wsO.Cells(r, 10).Value = upperICER(k)
        wsO.Cells(r, 11).Value = lowerNMB(k)
        wsO.Cells(r, 12).Value = baseNMB
        wsO.Cells(r, 13).Value = upperNMB(k)
        wsO.Cells(r, 14).Value = nmbSwing(k)

NextOWSA:
        DoEvents
    Next k

    ' Back to base case
    For j = 1 To N_PARAMS
        wsI.Cells(PARAM_ROWS(j), 16).Value = wsI.Cells(PARAM_ROWS(j), 7).Value
    Next j
    wsCtl.Range("ctrl_OWSAOn").Value = False
    Application.Calculate

    ' --- INDEPENDENT SORTING ARRAYS (unchanged logic) ----------------------------
    Dim incCountICER As Integer: incCountICER = 0
    Dim incCountNMB As Integer: incCountNMB = 0
    Dim idxICER(1 To MAXSC) As Integer
    Dim idxNMB(1 To MAXSC) As Integer

    For k = 1 To nSc
        If includeOWSA(k) Then
            If icerSwing(k) > 0 Then
                incCountICER = incCountICER + 1
                idxICER(incCountICER) = k
            End If
            If nmbSwing(k) > 0 Then
                incCountNMB = incCountNMB + 1
                idxNMB(incCountNMB) = k
            End If
        End If
    Next k

    Dim ii As Integer, jj As Integer, tempIdx As Integer
    For ii = 1 To incCountICER - 1
        For jj = 1 To incCountICER - ii
            If icerSwing(idxICER(jj)) < icerSwing(idxICER(jj + 1)) Then
                tempIdx = idxICER(jj): idxICER(jj) = idxICER(jj + 1): idxICER(jj + 1) = tempIdx
            End If
        Next jj
    Next ii

    For ii = 1 To incCountNMB - 1
        For jj = 1 To incCountNMB - ii
            If nmbSwing(idxNMB(jj)) < nmbSwing(idxNMB(jj + 1)) Then
                tempIdx = idxNMB(jj): idxNMB(jj) = idxNMB(jj + 1): idxNMB(jj + 1) = tempIdx
            End If
        Next jj
    Next ii

    ' --- WRITE FINAL TABLES TO ROW 40 (unchanged layout) ------------------------
    Dim outRow As Long: outRow = 40
    wsO.Range(wsO.Cells(outRow, 1), wsO.Cells(outRow + N_PARAMS + 5, 16)).ClearContents

    wsO.Cells(outRow, 1).Value = "Parameter"
    wsO.Cells(outRow, 2).Value = "Lower ICER"
    wsO.Cells(outRow, 3).Value = "Base ICER"
    wsO.Cells(outRow, 4).Value = "Upper ICER"
    wsO.Cells(outRow, 5).Value = "ICER Swing"

    wsO.Cells(outRow, 10).Value = "Parameter"
    wsO.Cells(outRow, 11).Value = "Lower NMB"
    wsO.Cells(outRow, 12).Value = "Base NMB"
    wsO.Cells(outRow, 13).Value = "Upper NMB"
    wsO.Cells(outRow, 14).Value = "NMB Swing"

    Dim si As Integer, sn As Integer
    For ii = 1 To incCountICER
        si = idxICER(ii)
        wsO.Cells(outRow + ii, 1).Value = paramName(si)
        wsO.Cells(outRow + ii, 2).Value = lowerICER(si)
        wsO.Cells(outRow + ii, 3).Value = baseICER
        wsO.Cells(outRow + ii, 4).Value = upperICER(si)
        wsO.Cells(outRow + ii, 5).Value = icerSwing(si)
    Next ii

    For ii = 1 To incCountNMB
        sn = idxNMB(ii)
        wsO.Cells(outRow + ii, 10).Value = paramName(sn)
        wsO.Cells(outRow + ii, 11).Value = lowerNMB(sn)
        wsO.Cells(outRow + ii, 12).Value = baseNMB
        wsO.Cells(outRow + ii, 13).Value = upperNMB(sn)
        wsO.Cells(outRow + ii, 14).Value = nmbSwing(sn)
    Next ii

    Application.ScreenUpdating = True
    Application.EnableEvents = True
    Application.StatusBar = False

    MsgBox "OWSA (paired) processed: " & nSc & " scenarios." & vbCrLf & _
           "Time: " & Format(Timer - t0, "0.0") & "s. Now run BuildTornado.", _
           vbInformation, "OWSA Complete"
End Sub

' ==============================================================================
' OWSALabel  (new helper used by RunOWSA)
' Maps the model name in Inputs col D to a readable label for the tornado.
' Only labels change; no cell, name or formula in the workbook is touched.
' Any name not listed is returned unchanged.
' ==============================================================================
Private Function OWSALabel(modelName As String) As String
    Select Case Trim(modelName)
        Case "age_start":                           OWSALabel = "Starting age"
        Case "discount_outcome":                    OWSALabel = "Discount rate, outcomes"
        Case "discount_cost":                       OWSALabel = "Discount rate, costs"
        Case "annual_probability_recurrent_MI":     OWSALabel = "Annual probability of recurrent MI"
        Case "annual_probability_recurrent_Stroke": OWSALabel = "Annual probability of recurrent stroke"
        Case "Mortality_MI":                        OWSALabel = "MI case fatality"
        Case "Mortality_Stroke":                    OWSALabel = "Stroke case fatality"
        Case "annual mortality_post_MI":            OWSALabel = "Annual mortality, post-MI"
        Case "Annual mortality- post_Stroke":       OWSALabel = "Annual mortality, post-stroke"
        Case "Cost_index_MI":                       OWSALabel = "Cost of MI episode"
        Case "Cost_recurrent_MI":                   OWSALabel = "Cost of recurrent MI episode"
        Case "Cost_index_Stroke":                   OWSALabel = "Cost of stroke episode"
        Case "Cost_recurrent_Stroke":               OWSALabel = "Cost of recurrent stroke episode"
        Case "Cost_annualTx_post_MI":               OWSALabel = "Annual cost, post-MI state"
        Case "Cost_annualTx_post_stroke":           OWSALabel = "Annual cost, post-stroke state"
        Case "Disutility_MI":                       OWSALabel = "Acute disutility, MI"
        Case "Disutility_Stroke":                   OWSALabel = "Acute disutility, stroke"
        Case Else:                                  OWSALabel = modelName
    End Select
End Function

' ==============================================================================
' EvalOWSA  (new helper used by RunOWSA)
' Recalculates the workbook and returns the cohort ICER and the per-person
' incremental NMB, exactly as the old RunOWSA computed them.
' ==============================================================================
Private Sub EvalOWSA(wsIG As Worksheet, wsUC As Worksheet, WTP As Double, _
                     COHORT As Long, ByRef icerOut As Double, ByRef nmbOut As Double)
    Application.Calculate
    Dim cIG As Double: cIG = wsIG.Cells(5, 3).Value
    Dim cUC As Double: cUC = wsUC.Cells(5, 3).Value
    Dim qIG As Double: qIG = wsIG.Cells(4, 3).Value
    Dim qUC As Double: qUC = wsUC.Cells(4, 3).Value
    Dim incC As Double: incC = cIG - cUC
    Dim incQ As Double: incQ = qIG - qUC
    If Abs(incQ) > 0.0001 Then
        icerOut = incC / incQ
    Else
        icerOut = 999999
    End If
    nmbOut = (incQ / COHORT) * WTP - (incC / COHORT)
End Sub
