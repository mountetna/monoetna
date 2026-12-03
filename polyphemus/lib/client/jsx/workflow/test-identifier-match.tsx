import {json_post,json_error} from 'etna-js/utils/fetch';
import { getDocuments } from 'etna-js/api/magma_api';
import { MetisFile, Script } from '../polyphemus';
import Typography from '@material-ui/core/Typography';
import Dialog from '@material-ui/core/Dialog';
import DialogActions from '@material-ui/core/DialogActions';
import DialogContent from '@material-ui/core/DialogContent';
import DialogContentText from '@material-ui/core/DialogContentText';
import DialogTitle from '@material-ui/core/DialogTitle';

import Table from '@material-ui/core/Table';
import TableBody from '@material-ui/core/TableBody';
import TableCell from '@material-ui/core/TableCell';
import TableContainer from '@material-ui/core/TableContainer';
import TableHead from '@material-ui/core/TableHead';
import TableRow from '@material-ui/core/TableRow';
import Grid from '@material-ui/core/Grid';
import Button from '@material-ui/core/Button';
import { dateFormat, authorFormat } from 'etna-js/utils/format';
import {makeStyles, Theme} from '@material-ui/core/styles';
import React, {
  useState,
  useEffect,
  useCallback,
  useContext,
  useMemo
} from 'react';

const useStyles = makeStyles((theme: Theme) => ({
  container: {
    maxHeight: '50vh'
  }
}));

const TestIdentifierMatch = ({projectName,modelName,script,className}:{
  projectName: string;
  modelName: string;
  script: Script;
  className: string;
}) => {
  const [ identifiers, setIdentifiers ] = useState<{[k:string]: any}>({});
  const [ showMatches, setShowMatches ] = useState<boolean>(false);
  const [ error, setError ] = useState<string|null>(null);

  const hideMatches = () => {
    setShowMatches(false);
    setError(null);
  }

  const classes = useStyles();
  const {identifier_match, attribute_name} = script

  console.log({script})

  const testMatch = useCallback(() => {
    const regex = new RegExp(identifier_match);
    getDocuments({
      project_name: projectName,
      model_name: modelName,
      record_names: 'all',
      attribute_names: attribute_name ? [attribute_name] : 'identifier',
    }, fetch).then(
      (ret) => {
        setIdentifiers(Object.fromEntries(
          Object.entries(ret.models[modelName].documents)
          .filter(([id]) => (identifier_match!='' ? regex.test(id) : true))
          .map(([id, atts]) => [id, attribute_name in atts ? atts[attribute_name] : ''])
        ))
      }
    ).catch(
      json_error( error => setError(error))
    );
    setShowMatches(true);
  }, [identifier_match]);

  return <Grid className={className} item xs={2}>
    <Button onClick={ testMatch }>Test</Button>
    <Dialog fullWidth maxWidth='lg' open={ showMatches } onClose={ hideMatches }>
      <DialogTitle>Matching Identifiers</DialogTitle>
      <DialogContent>
        {
          error && <DialogContentText><Typography color="error">{error}</Typography></DialogContentText>
        }
        <TableContainer className={classes.container}>
          <Table stickyHeader>
            <TableHead>
              <TableRow>
                <TableCell>Identifier</TableCell>
                <TableCell align="right">{`Current ${attribute_name || '\'attribute_name\''} values`}</TableCell>
              </TableRow>
            </TableHead>
            <TableBody>
              { Object.entries(identifiers).map( ([id, att_val]) => <TableRow key={id}>
                  <TableCell>{id}</TableCell>
                  <TableCell align="right">{att_val}</TableCell>
                </TableRow>
                )
              }
            </TableBody>
          </Table>
        </TableContainer>
      </DialogContent>
      <DialogActions>
        <Button onClick={hideMatches} color="secondary">
          Cancel
        </Button>
      </DialogActions>
    </Dialog>
  </Grid>
};

export default TestIdentifierMatch;
